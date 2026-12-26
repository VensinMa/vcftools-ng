#!/usr/bin/env bash
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
previous=${3:-}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-ld-compressed.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8
unset VCFTOOLS_NG_TEST_LD_INPUT_GENERIC

# The deletion overlaps several coordinate windows. Each contig ends at
# POS=N+1 and spans more than one block of 64 LD pair origins.
awk 'BEGIN {
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=68>"
    print "##contig=<ID=chr2,length=68>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
    print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
    print "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">"
    print "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">"
    print "##FORMAT=<ID=RNC,Number=2,Type=Character,Description=\"No call reason\">"
    printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i=1; i<=65; ++i) printf "\tS%d",i
    print ""
    split("0/0 0/1 1/1 1|0 0|0 1|1 ./1 1/. .|. ./.",calls," ")
    for (c=1; c<=2; ++c) for (p=1; p<=69; ++p) {
        fmt=(p%13 ? "GT:DP:AD:GQ:PL:RNC" : "GT:DP")
        printf "chr%d\t%d\t.\t%s\tC\t%d\tPASS\t.\t%s",c,p,(p==31 ? "CCCCCCCCCCCC" : "A"),(p%9 ? 40 : 10),fmt
        for (i=1; i<=65; ++i) {
            gt=calls[1+((i*p+c+int(i/4))%10)]
            if (p>=68) gt=calls[1+(i%3)]
            field=gt ":" ((i+p)%21)
            if (fmt!="GT:DP")
                field=field (i%7 ? ":4,8:27:27,0,44:.." : ":.,.:6:.:II")
            # A late fallback after most samples were already projected.
            if (i==65 && p==17) field="1:7:0,7:19:19,0:.."
            if (i==65 && p==33) field="0/1:1234567890:1,3:20:.:.."
            if (i==65 && p==49) field="0/1"
            printf "\t%s",field
        }
        print ""
    }
}' >"$work/source.vcf"
gzip -c "$work/source.vcf" >"$work/gzip.vcf.gz"
"$bcftools" view --no-version -Oz -o "$work/tbi.vcf.gz" "$work/source.vcf"
cp "$work/tbi.vcf.gz" "$work/csi.vcf.gz"
"$bcftools" index --tbi "$work/tbi.vcf.gz"
"$bcftools" index --csi "$work/csi.vcf.gz"
"$bcftools" view --no-version -Ob -o "$work/source.bcf" "$work/source.vcf"
"$bcftools" index --csi "$work/source.bcf"
printf 'S65\nS1\nS2\nS8\nS33\nS64\n' >"$work/keep"

check_case() {
    local name=$1
    shift
    local ref="$work/$name-ref" out mode kind backend input hits suffix
    local args=(--geno-r2 --batch-size 17 "$@")
    local suffixes=(geno.ld)
    if [[ $name == combined ]]; then suffixes+=(frq.count lmiss); fi
    VCFTOOLS_NG_TEST_LD_INPUT_GENERIC=1 "$ng" --vcf "$work/source.vcf" \
        --input-backend stream --threads 1 "${args[@]}" --out "$ref"
    test "$(wc -l <"$ref.geno.ld")" -gt 1
    for mode in tbi-indexed csi-indexed tbi-stream gzip-stream bcf-stream bcf-indexed; do
        kind=${mode%-*}
        backend=${mode#*-}
        input=(--gzvcf "$work/$kind.vcf.gz")
        if [[ $kind == bcf ]]; then input=(--bcf "$work/source.bcf"); fi
        out="$work/$name-$mode"
        "$ng" "${input[@]}" --input-backend "$backend" --threads 8 "${args[@]}" --out "$out"
        if [[ $backend == indexed ]]; then
            grep -Fxq 'Selected backend: indexed-regions' "$out.log"
            if [[ $name == all ]]; then
                awk '/^Planned input shards:/ {n=$4} END {exit !(n>2)}' "$out.log"
            fi
        else
            grep -Fxq 'Selected backend: stream' "$out.log"
        fi
        hits=$(awk '/^LD GT-only projected records:/ {print $NF}' "$out.log")
        if [[ $name == all && $kind != bcf ]]; then
            if [[ ! $hits =~ ^[0-9]+$ ]] || (( hits < 1 || hits >= 138 )); then
                echo "Expected both projection and fallback in $mode, got ${hits:-none}" >&2
                exit 1
            fi
        elif [[ $name == filtered || $name == combined || $kind == bcf ]]; then
            test "${hits:-0}" = 0
        fi
        if [[ -n $previous ]]; then
            "$previous" "${input[@]}" --input-backend "$backend" --threads 8 \
                "${args[@]}" --out "$out-prev"
        fi
        for suffix in "${suffixes[@]}"; do
            cmp "$ref.$suffix" "$out.$suffix"
            if [[ -n $previous ]]; then cmp "$out-prev.$suffix" "$out.$suffix"; fi
        done
    done
}

check_case all --ld-window 7
check_case bounded --ld-window 11 --ld-window-min 2 --ld-window-bp 5 --ld-window-bp-min 3
check_case selected --ld-window 7 --keep "$work/keep" --chr chr2 --from-bp 31
check_case filtered --ld-window 7 --minDP 6 --minGQ 10 --minQ 30
check_case combined --ld-window 7 --counts --missing-site

# Independent pair count, monotone output order and the last pair on each contig.
awk 'NR==1 {next}
     $1<chr || ($1==chr && ($2<left || ($2==left && $3<=right))) {exit 1}
     {chr=$1; left=$2; right=$3; ++pairs[chr]}
     $2==68 && $3==69 && $4==65 && $5==1 {++tail}
     END {if (pairs["chr1"]!=455 || pairs["chr2"]!=455 || tail!=2) exit 1}' \
    "$work/all-ref.geno.ld"

# Leave the first records on each contig valid for index validation. Damage
# only S65, after all the selected samples, on a GT:DP row near EOF.
printf 'S1\nS2\n' >"$work/two"
awk 'BEGIN {FS=OFS="\t"}
     $1=="chr2" && $2==65 && $9=="GT:DP" && NF==74 {
         $NF="0/1:12x"
         ++changed
     }
     {print}
     END {if (changed!=1) exit 1}' "$work/source.vcf" >"$work/bad-dp.vcf"

check_bad_dp() {
    local bad_input=$1 backend=$2 expected=$3 diagnostic=$4
    local generic out status
    # Both HTSlib alone and the projection path must report a parse error,
    # not EOF, a backend setup failure, or a successful partial result.
    for generic in 1 0; do
        out="$work/bad-$backend-$generic"
        cp "$work/all-ref.geno.ld" "$out.geno.ld"
        status=0
        VCFTOOLS_NG_TEST_LD_INPUT_GENERIC=$generic "$ng" --gzvcf "$bad_input" \
            --input-backend "$backend" --threads 8 --batch-size 17 \
            --geno-r2 --ld-window 7 --keep "$work/two" --out "$out" \
            2>"$out.stderr" || status=$?
        if ((status != 1)) ||
           ! grep -Fxq "Selected backend: $expected" "$out.log" ||
           ! grep -Fq "Error: $diagnostic" "$out.log"; then
            echo "Expected malformed DP failure ($backend, generic=$generic), got $status" >&2
            cat "$out.stderr" >&2
            exit 1
        fi
        cmp "$work/all-ref.geno.ld" "$out.geno.ld"
        test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
    done
}

gzip -c "$work/bad-dp.vcf" >"$work/bad-gzip.vcf.gz"
check_bad_dp "$work/bad-gzip.vcf.gz" stream stream \
    'HTSlib reported a truncated, malformed, or unreadable variant stream'

check_contig_case() {
    local kind=$1 name=$2 suffix=$3 lines=$4
    shift 4
    local vcf="$work/dict-$kind.vcf.gz" out="$work/dict-$kind-$name"
    VCFTOOLS_NG_TEST_LD_INPUT_GENERIC=1 "$ng" --gzvcf "$vcf" \
        --input-backend stream --threads 4 "$@" --out "$out-ref"
    "$ng" --gzvcf "$vcf" --input-backend indexed --threads 8 "$@" --out "$out"
    grep -Fxq 'Selected backend: stream' "$out-ref.log"
    grep -Fxq 'Selected backend: indexed-regions' "$out.log"
    test "$(wc -l <"$out.$suffix")" -eq "$lines"
    cmp "$out-ref.$suffix" "$out.$suffix"
    if [[ -n $previous ]]; then
        "$previous" --gzvcf "$vcf" --input-backend indexed --threads 8 "$@" --out "$out-prev"
        cmp "$out-prev.$suffix" "$out.$suffix"
    fi
}

# bcftools view would parse and reject the malformed FORMAT before the test.
# Index the actual damaged text by coordinate, without decoding sample fields.
if command -v bgzip >/dev/null && command -v tabix >/dev/null; then
    bgzip -c "$work/bad-dp.vcf" >"$work/bad-bgzf.vcf.gz"
    tabix -p vcf "$work/bad-bgzf.vcf.gz"
    check_bad_dp "$work/bad-bgzf.vcf.gz" indexed indexed-regions \
        'Could not parse indexed VCF record in shard'

    # Tabix assigns TIDs in body order (A,B,C), while the header assigns
    # RIDs in declaration order (B,A). HTSlib must add C from the index
    # before the parser headers are copied. Preserve the original text.
    bgzip -c >"$work/dict-tbi.vcf.gz" <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chrB,length=100>
##contig=<ID=chrA,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
chrA	1	.	A	C	40	PASS	.	GT:DP	0/0:4	0/1:5	1/1:6
chrA	99	.	G	T	40	PASS	.	GT:DP	1/1:8	0/1:4	0/0:7
chrB	2	.	T	G	40	PASS	.	GT:DP	0/1:7	1/1:6	0/0:4
chrB	98	.	C	A	40	PASS	.	GT:DP	1/1:4	0/1:9	0/0:5
chrC	3	.	A	G	40	PASS	.	GT:DP	1/1:5	0/0:4	0/1:7
chrC	97	.	C	T	40	PASS	.	GT:DP	0/0:9	1/1:5	0/1:4
VCF
    cp "$work/dict-tbi.vcf.gz" "$work/dict-csi.vcf.gz"
    tabix -p vcf "$work/dict-tbi.vcf.gz"
    tabix -C -p vcf "$work/dict-csi.vcf.gz"
    for kind in tbi csi; do
        test -s "$work/dict-$kind.vcf.gz.$kind"
        check_contig_case "$kind" all geno.ld 4 --geno-r2 --ld-window 1
        check_contig_case "$kind" added geno.ld 2 --geno-r2 --ld-window 1 --chr chrC
        check_contig_case "$kind" depth frq.count 7 --counts --minDP 5
        awk 'NR>1 && $4!=4 {exit 1}' "$work/dict-$kind-depth.frq.count"
    done
else
    echo 'Skipping malformed BGZF and contig dictionary cases: bgzip or tabix unavailable' >&2
fi
