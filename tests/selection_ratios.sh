#!/usr/bin/env bash
# Indexed selection must agree with the stream regardless of how many
# columns are retained, where they occur or how the subset is specified.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-selection-ratios.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8

# Alternate simple and extended FORMAT records with rows requiring the
# full parser. At POS=1, DP identifies each source column even after masking.
awk 'BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=48>"
    print "##contig=<ID=chr2,length=48>"
    print "##INFO=<ID=K,Number=1,Type=Integer,Description=\"Label\">"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    print "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">"
    print "##FORMAT=<ID=RNC,Number=1,Type=String,Description=\"No call reason\">"
    printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i=1; i<=24; ++i) printf "\tS%d",i
    print ""
    split("0/1 0|0 1/1 ./1 0|. ./. 1|0",gts," ")
    split(".. A1 NO_CALL . x.y",rncs," ")
    for (c=1; c<=2; ++c) for (p=1; p<=48; ++p) {
        fmt=(c==1 && p>10 ? "GT" : "GT:DP:AD:GQ:PL:RNC")
        if (p==9) fmt="GT:GQ:AD:DP:PL:RNC"
        if (p==10) fmt="GT:AD:GQ"
        if (c==2 && p==11) fmt="GT:DP:PL"
        if (c==2 && p==12) fmt="GT:AD:PL"
        if (c==2 && p==13) fmt="AD:GT:GQ:DP"
        printf "chr%d\t%d\t.\tA\t%s\t%d\tPASS\tK=%d\t%s",c,p,(p==5 ? "G,T" : "C"),(p==8 ? 10 : 40),p,fmt
        for (i=1; i<=24; ++i) {
            gt=gts[1+(i+p+c)%7]
            dp=(i+3*p)%39
            gq=(i%4==0 ? 7 : 30)
            rnc=(p==4 ? rncs[1+i%5] : "..")
            if (p==1) {gt="0/1"; dp=i}
            if (p==2 && i%2==0) gt=(i%4 ? "1" : ".")
            value=gt ":" dp ":4,8:" gq ":9,0,12:" rnc
            if (p==2 && i%2==0) value=gt ":" dp ":4,8:" gq ":9,0:.."
            if (p==3 && i%3==0) value="./.:.:.:.:.:."
            if (p==5) value=(i%2 ? "1/2" : "2|.") ":12:1,3,8:30:2,3,4,5,6,7:.."
            if (p==6 && i%3==1) value=gt
            if (p==7 && i%3==2) value=gt ":12:.:.:.:LONG"
            if (fmt=="GT:GQ:AD:DP:PL:RNC") value=gt ":" gq ":4,8:" dp ":9,0,12:.."
            if (fmt=="GT:AD:GQ") value=gt ":4,8:" gq
            if (fmt=="GT:DP:PL") value=gt ":" dp ":9,0,12"
            if (fmt=="GT:AD:PL") value=gt ":4,8:9,0,12"
            if (fmt=="AD:GT:GQ:DP") value="4,8:" gt ":" gq ":" dp
            if (fmt=="GT") value=gt
            printf "\t%s",value
        }
        print ""
    }
}' > "$work/input.vcf"

bgzip=${BGZIP:-$(dirname "$bcftools")/bgzip}
if [[ ! -x $bgzip ]]; then bgzip=bgzip; fi
if command -v "$bgzip" >/dev/null; then
    "$bgzip" -c "$work/input.vcf" > "$work/input.vcf.gz"
else
    "$bcftools" view --no-version -Oz -o "$work/input.vcf.gz" "$work/input.vcf"
fi
"$bcftools" index --tbi "$work/input.vcf.gz"
printf 'chr2 48\nchr1 1\nchr2 4\nchr1 2\nchr1 8\nchr1 47\nchr1 5\nchr2 6\nchr2 7\nchr2 3\nchr1 1\n' > "$work/positions"
printf 'chr2 9\nchr2 10\nchr2 11\nchr2 12\nchr2 13\n' >> "$work/positions"

# Reverse the list order. Both complementary selectors must produce the
# same ascending VCF columns. S23 is omitted in every non-full spread set.
make_lists() {
    local count=$1 layout=$2
    : > "$work/remove"
    awk -v n="$count" -v layout="$layout" -v dir="$work" 'BEGIN {
        for (j=0; j<n; ++j) {
            i=(layout=="late" ? 25-n+j : 1+int(23*j/(n-1)))
            keep[i]=1
            print "S" i > (dir "/names")
        }
        for (i=24; i>=1; --i)
            print "S" i > (dir (keep[i] ? "/keep" : "/remove"))
    }'
}

check_case() {
    local count=$1 layout=$2 scope=$3 profile=${4:-recode}
    local backend expected selector out suffix kept=94
    local args=(--minQ 20) suffixes=()
    case $profile in
        recode|masked)
            args+=(--counts --site-depth --minDP 5 --maxDP 35 --minGQ 20)
            suffixes+=(frq.count ldepth)
            if [[ $profile == recode ]]; then
                args+=(--freq --missing-site --site-mean-depth --recode-vcf --recode-INFO-all)
                suffixes+=(frq lmiss ldepth.mean recode.vcf)
            fi ;;
        gt)    args+=(--counts); suffixes+=(frq.count) ;;
        depth) args+=(--site-depth); suffixes+=(ldepth) ;;
        gq)    args+=(--counts --minGQ 20); suffixes+=(frq.count) ;;
    esac
    if [[ $scope == sparse ]]; then
        args+=(--positions "$work/positions")
        kept=14
    fi
    local prefix="$work/$count-$layout-$scope-$profile"
    for selector in keep remove; do
        for backend in stream indexed; do
            out="$prefix-$selector-$backend"
            expected=stream
            if [[ $backend == indexed ]]; then expected=indexed-regions; fi
            "$ng" --gzvcf "$work/input.vcf.gz" --threads 8 --batch-size 7 \
                --input-backend "$backend" "--$selector" "$work/$selector" \
                "${args[@]}" --out "$out"
            grep -Fxq "Selected backend: $expected" "$out.log"
            grep -Fxq "Selected samples: $count" "$out.log"
            grep -Fxq 'Total sites: 96' "$out.log"
            grep -Fxq "Kept sites: $kept" "$out.log"
            # Exercise both sides of the old quarter-width cutoff without
            # constraining how many unusual records need a full parse.
            if [[ $profile != recode && $backend == indexed && ($count == 3 || $count == 7) ]]; then
                grep -Eq '^Indexed VCF sample-projected records: [1-9][0-9]*$' "$out.log"
            fi
            if [[ $profile == recode && $backend == indexed && $scope == all ]]; then
                if (( count >= 12 && count <= 19 )); then
                    grep -Eq '^Indexed VCF sample-projected records: [1-9][0-9]*$' "$out.log"
                elif (( count >= 20 )); then
                    ! grep -Eq '^Indexed VCF sample-projected records: [1-9][0-9]*$' "$out.log" || return 1
                fi
            fi
            if [[ $out != "$prefix-keep-stream" ]]; then
                for suffix in "${suffixes[@]}"; do
                    cmp "$prefix-keep-stream.$suffix" "$out.$suffix"
                done
            fi
        done
    done
    if [[ $profile == masked ]]; then
        for suffix in "${suffixes[@]}"; do
            cmp "$work/$count-$layout-$scope-recode-keep-stream.$suffix" "$prefix-keep-stream.$suffix"
        done
    fi
    if [[ $profile != recode ]]; then return; fi

    # Independently check identities, original sample indices, both mask
    # causes, and that filtering changed the expected number of rows.
    awk -v n="$count" -v kept="$kept" '
        NR==FNR {names[NR]=$1; next}
        /^#CHROM/ {
            for (i=1; i<=n; ++i) if ($(i+9)!=names[i]) bad=1
            ++headers
        }
        !/^#/ {
            ++rows
            if (NF!=9+n || $2==8) bad=1
            if ($1!="chr1" || $2!=1) next
            ++checks
            for (i=1; i<=n; ++i) {
                id=substr(names[i],2)+0
                split($(i+9),v,":")
                if (v[2]!=id || v[1]!=(id<5 || id%4==0 ? "./." : "0/1")) bad=1
            }
        }
        END {exit bad || headers!=1 || rows!=kept || checks!=1}
    ' "$work/names" "$prefix-keep-stream.recode.vcf"
}

# 1/8, 1/4, one column above 1/4, 1/2, 2/3, 3/4 and all columns.
for count in 3 6 7 12 13 16 18 19 20 24; do
    for layout in spread late; do
        if [[ $layout == late && $count == 24 ]]; then continue; fi
        make_lists "$count" "$layout"
        check_case "$count" "$layout" all
        check_case "$count" "$layout" sparse
        check_case "$count" "$layout" all masked
        if [[ $count == 7 ]]; then
            # Retain DP, GQ, neither or both while omitting AD/PL/RNC.
            for profile in depth gq gt masked; do
                check_case "$count" "$layout" sparse "$profile"
            done
        fi
    done
done

# Both compressed-only spellings must project the same columns as plain
# recode. Check the default INFO removal as well as filtered joint output.
for count in 3 12 16 18; do
    make_lists "$count" spread
    args=(--gzvcf "$work/input.vcf.gz" --threads 8 --batch-size 7)
    if [[ $count == 18 ]]; then
        ref="$work/plain-no-info"
        "$ng" "${args[@]}" --input-backend stream --keep "$work/keep" --recode-vcf --out "$ref"
    else
        ref="$work/$count-spread-all-recode-keep-stream"
        args+=(--minQ 20 --minDP 5 --maxDP 35 --minGQ 20 --counts --recode-INFO-all)
    fi
    for option in recode recode-vcf-gz; do
        selector=keep
        if [[ $option == recode-vcf-gz ]]; then selector=remove; fi
        out="$work/bgzf-$count-$option"
        "$ng" "${args[@]}" --input-backend indexed "--$selector" "$work/$selector" \
            "--$option" --out "$out"
        grep -Fxq 'Selected backend: indexed-regions' "$out.log"
        grep -Fxq "Selected samples: $count" "$out.log"
        grep -Eq '^Indexed VCF sample-projected records: [1-9][0-9]*$' "$out.log"
        test ! -e "$out.recode.vcf"
        gzip -dc "$out.recode.vcf.gz" | cmp - "$ref.recode.vcf"
        if [[ $count != 18 ]]; then cmp "$ref.frq.count" "$out.frq.count"; fi
    done
    cmp "$work/bgzf-$count-recode.recode.vcf.gz" "$work/bgzf-$count-recode-vcf-gz.recode.vcf.gz"
done

# A corrupt discarded sample must still fail even if its site is also
# outside the requested coordinates. Index raw text without parsing it.
if ! command -v "$bgzip" >/dev/null; then
    echo 'Skipping malformed TBI cases: bgzip unavailable' >&2
    exit 0
fi
check_error() {
    local file=$1 selector=$2 profile=$3 backend out status suffix
    local args=()
    case $profile in
        recode) args+=(--recode-vcf); suffix=recode.vcf ;;
        masked) args+=(--counts --site-depth --minGQ 20 --minDP 5); suffix=ldepth ;;
        gt) args+=(--counts); suffix=frq.count ;;
    esac
    if [[ $selector == remove ]]; then args+=(--positions "$work/positions"); fi
    for backend in stream indexed; do
        out="$file-$count-$selector-$profile-$backend"
        printf 'previous result\n' > "$out.$suffix"
        status=0
        "$ng" --gzvcf "$file" --threads 8 --input-backend "$backend" \
            "--$selector" "$work/$selector" "${args[@]}" --out "$out" \
            2>"$out.stderr" || status=$?
        test "$status" -eq 1
        if [[ $backend == indexed ]]; then
            grep -Fxq 'Selected backend: indexed-regions' "$out.log"
            grep -Fq 'Error: Could not parse indexed VCF record in shard' "$out.log"
        else
            grep -Fxq 'Selected backend: stream' "$out.log"
            grep -Fq 'Error: HTSlib reported a truncated, malformed, or unreadable' "$out.log"
        fi
        printf 'previous result\n' | cmp - "$out.$suffix"
    done
}

for defect in gt extended ad; do
    bad="$work/$defect.vcf.gz"
    # Damage unselected S23 in both GT layouts. For AD corrupt selected S24
    # instead, since its AD array is discarded by all statistics queries.
    awk -v defect="$defect" 'BEGIN {FS=OFS="\t"}
        $1==(defect=="gt" ? "chr1" : "chr2") && $2==42 {
            if (defect=="ad") changed+=sub(/:4,8:/,":4,8x:",$33)
            else changed+=sub(/^[^:]+/,"0/x",$32)
        }
        {print}
        END {if (changed!=1) exit 1}' "$work/input.vcf" | "$bgzip" -c > "$bad"
    "$bcftools" index --tbi "$bad"
    for count in 3 7 18; do
        make_lists "$count" spread
        grep -Fxq S23 "$work/remove"
        for selector in keep remove; do
            check_error "$bad" "$selector" recode
            check_error "$bad" "$selector" masked
            if [[ $defect == ad ]]; then check_error "$bad" "$selector" gt; fi
        done
    done
done
test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
