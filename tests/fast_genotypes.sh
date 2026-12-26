#!/usr/bin/env bash
# Check all-sample text GT counting against the generic per-sample decoder.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-fast-gt.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=4
bgzip=${BGZIP:-$(dirname "$bcftools")/bgzip}
if [[ ! -x $bgzip ]]; then bgzip=bgzip; fi

index_vcf() {
    if command -v "$bgzip" >/dev/null; then
        "$bgzip" -c "$1" > "$1.gz"
    else
        "$bcftools" view --no-version -Oz -o "$1.gz" "$1"
    fi
    "$bcftools" index --tbi "$1.gz"
}

for n in 1 2 17 65 128; do
    vcf="$work/$n.vcf"
    awk -v n="$n" 'BEGIN {
        print "##fileformat=VCFv4.2"
        print "##contig=<ID=chr1,length=96>"
        print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        print "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">"
        print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
        printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        for (i=1; i<=n; ++i) printf "\tS%d",i
        print ""
        m=split("0/0 0/1 0|1 1|0 1/1 1|1 ./. .|. .|1 1/. 0/. ./0",calls)
        for (p=1; p<=96; ++p) {
            fmt=(p%2 ? "GT" : "GT:DP:AD")
            alt="C"
            if (p==7) alt="C,G"
            if (p==9) alt="C,G,T,AA,AC,AG,AT,CA,CC,CG,CT,GA,GC,GG,GT,TA,TC"
            if (p==10) fmt="DP:GT"
            if (p==11) fmt="DP"
            if (p==13) alt="."
            printf "chr1\t%d\t.\tA\t%s\t30\tPASS\t.\t%s",p,alt,fmt
            for (i=1; i<=n; ++i) {
                gt=calls[1+(i+p)%m]
                if (p==1) gt="0|1"
                if (p==2) gt="1/1"
                if (p==3) gt="0/."
                if (p==4) gt="./."
                if (p==5 || p==6) gt=(i==n ? "1" : "0/1")
                if (p==7 && i==n) gt="2|1"
                if (p==8 && i==n) gt="."
                if (p==9 && i==n) gt="17/10"
                if (p==13) gt="0/0"
                val=gt
                if (fmt=="GT:DP:AD" && !(p==12 && i==n))
                    val=gt (i%3 ? ":9:0,9" : ":12345:12340,5")
                if (fmt=="DP:GT") val="12:" gt
                if (fmt=="DP") val="11"
                printf "\t%s",val
            }
            print ""
        }
    }' > "$vcf"
    index_vcf "$vcf"
    ref="$work/ref-$n"
    VCFTOOLS_NG_TEST_PARSER=generic "$ng" --vcf "$vcf" --threads 1 \
        --counts --freq --out "$ref" 2>"$ref.stderr"
    awk -v n="$n" 'BEGIN {OFS="\t"}
        NR==2 {print "chr1",1,2,2*n,"A:" n,"C:" n}
        NR==3 {print "chr1",2,2,2*n,"A:0","C:" 2*n}
        NR==4 {print "chr1",3,2,n,"A:" n,"C:0"}
        NR==5 {print "chr1",4,2,0,"A:0","C:0"}
        NR==6 || NR==7 {print "chr1",NR-1,2,2*n-1,"A:" (n-1),"C:" n}
        END {exit NR!=97}' "$ref.frq.count" | cmp - <(sed -n '2,7p' "$ref.frq.count")

    for kind in plain bgzf; do
        input=(--vcf "$vcf")
        if [[ $kind == bgzf ]]; then input=(--gzvcf "$vcf.gz"); fi
        for t in 1 4 default; do
            threads=()
            if [[ $t != default ]]; then threads=(--threads "$t"); fi
            for mode in counts freq both; do
                flags=("--$mode")
                if [[ $mode == both ]]; then flags=(--counts --freq); fi
                out="$work/$n-$kind-$t-$mode"
                "$ng" "${input[@]}" "${threads[@]}" "${flags[@]}" --out "$out" 2>"$out.stderr"
                grep -Fxq 'Kept sites: 96' "$out.log"
                grep -Fxq "Selected samples: $n" "$out.log"
                backend=$kind
                if [[ $kind == bgzf && $t == 4 ]]; then backend=indexed-bgzf; fi
                if [[ $kind == bgzf && $t == default ]]; then backend='(indexed-)?bgzf'; fi
                grep -Exq "Selected backend: fast-(counts|site-stats)-$backend" "$out.log"
                if [[ $mode != freq ]]; then cmp "$ref.frq.count" "$out.frq.count"; fi
                if [[ $mode != counts ]]; then cmp "$ref.frq" "$out.frq"; fi
            done
        done
    done
done

# Valid-looking leading bytes must not hide a bad GT in the very last sample.
for defect in allele triploid longer suffix; do
    bad="$work/$defect.vcf"
    awk -v defect="$defect" 'BEGIN {FS=OFS="\t"}
        $2==96 {
            if (defect=="allele") { $9="GT"; for(i=10;i<NF;i++) $i="0/1"; $NF="0/2" }
            if (defect=="triploid") $NF="0/1/1:9:0,9"
            if (defect=="longer") $NF="0/10:9:0,9"
            if (defect=="suffix") $NF="0/1x:9:0,9"
        } {print}' "$work/128.vcf" > "$bad"
    message='Invalid GT allele'
    if [[ $defect == triploid ]]; then message='Polyploid genotype'; fi
    for kind in plain bgzf; do
        input=(--vcf "$bad")
        if [[ $kind == bgzf ]]; then
            # bcftools view cannot encode non-numeric allele text.
            if [[ $defect == suffix ]] && ! command -v "$bgzip" >/dev/null; then continue; fi
            index_vcf "$bad"
            input=(--gzvcf "$bad.gz")
        fi
        for mode in counts freq both; do
            flags=("--$mode")
            if [[ $mode == both ]]; then flags=(--counts --freq); fi
            out="$work/reject-$defect-$kind-$mode"
            previous="$out.frq.count"
            if [[ $mode == freq ]]; then previous="$out.frq"; fi
            printf 'previous\n' > "$previous"
            status=0
            "$ng" "${input[@]}" --threads 4 "${flags[@]}" --out "$out" 2>"$out.stderr" || status=$?
            test "$status" -eq 1
            grep -Fq "$message" "$out.stderr"
            printf 'previous\n' | cmp - "$previous"
            if [[ $mode == both ]]; then test ! -e "$out.frq"; fi
        done
    done
done

# Move the first tab and the row end across both 16-byte loads, measured
# from the beginning of DP. Keep raw empty and omitted fields intact.
depth="$work/depth.vcf"
awk 'BEGIN {
        m=split("0|. 1|. .|. .|1 0/. ./1 1/1 0|1",gt)
        split(". -1 0 9 10 99 100 007 10000 2147483647 -2147483648 -0 34 4 19 35",dp)
    }
    /^#CHROM/ {print "##FORMAT=<ID=X,Number=1,Type=String,Description=\"Extra value\">"}
    /^#/ {print; next}
    $2<=36 {
        fmt=($2==31 ? "DP:X" : $2==32 ? "GT:AD:DP" : $2==33 ? "GT:DP" : "GT:DP:AD:X")
        printf "chr1\t%d\t.\tA\tC\t30\tPASS\t.\t%s",$2,fmt
        for (i=1; i<=17; ++i) {
            g=gt[1+(i-1)%m]
            d=(i==17 ? "" : dp[i])
            if ($2<=28) {
                d="12"
                if (i==17 && $2==28) g="1"
            }
            width=($2==29 ? 4096 : $2)
            v=g ":" d ":3,9:" sprintf("%0*d",width,1)
            if ($2==30 && i==17) v="1|."
            if ($2==31) v=d ":x"
            if ($2==32) v=g ":3,9:" d
            if ($2==33) v=g ":" d
            if ($2==34 && i==17) v=".:3:1,2:x"
            if ($2==35 && i==17) v="0/1::.:x"
            printf "\t%s",v
        }
        print ""
    }' "$work/17.vcf" > "$depth"
stats=(--counts --site-depth --site-mean-depth --missing-site --freq)
ref="$work/depth-generic"
VCFTOOLS_NG_TEST_PARSER=generic "$ng" --vcf "$depth" --threads 1 \
    "${stats[@]}" --out "$ref" 2>"$ref.stderr"
# Seven phased missing second alleles are excluded from N_DATA, while
# each .|. still contributes one missing allele.
awk 'NR==2 {ok=($3==27 && $5==8)} END {exit !ok || NR!=37}' "$ref.lmiss"
awk 'NR==2 {exit !($3==204 && $4==2448)}' "$ref.ldepth"
for kind in plain indexed-bgzf; do
    input=(--vcf "$depth")
    if [[ $kind == indexed-bgzf ]]; then
        if ! command -v "$bgzip" >/dev/null; then continue; fi
        index_vcf "$depth"
        input=(--gzvcf "$depth.gz")
    fi
    out="$work/depth-$kind"
    "$ng" "${input[@]}" --threads 4 "${stats[@]}" --out "$out" 2>"$out.stderr"
    grep -Fxq "Selected backend: fast-site-stats-$kind" "$out.log"
    for suffix in frq.count ldepth ldepth.mean lmiss frq; do
        cmp "$ref.$suffix" "$out.$suffix"
    done
done

# The scan also feeds site filters. In particular the historical lmiss
# adjustment for a phased trailing dot must not change call-rate filtering.
for mode in frequency depth; do
    if [[ $mode == frequency ]]; then
        filters=(--max-missing 0.5 --maf 0.05 --non-ref-ac 1)
    else
        filters=(--min-meanDP 5 --max-meanDP 100 --max-missing-count 15)
    fi
    ref="$work/$mode-ref"
    out="$work/$mode-scan"
    VCFTOOLS_NG_TEST_PARSER=generic "$ng" --vcf "$depth" --threads 1 \
        "${stats[@]}" --site-pi "${filters[@]}" --out "$ref" 2>"$ref.stderr"
    "$ng" --vcf "$depth" --threads 4 "${stats[@]}" --site-pi "${filters[@]}" \
        --out "$out" 2>"$out.stderr"
    awk 'END {exit NR<=1 || NR>=37}' "$ref.frq.count"
    for suffix in frq.count ldepth ldepth.mean lmiss frq sites.pi; do
        cmp "$ref.$suffix" "$out.$suffix"
    done
done

for invalid in 12x 2147483648 triploid; do
    bad="$work/depth-$invalid.vcf"
    awk -v invalid="$invalid" 'BEGIN {FS=OFS="\t"}
        $2==36 {$NF=(invalid=="triploid" ? "1/0/1:8:3,5:x" : "0|1:" invalid ":3,5:x")}
        {print}' "$depth" > "$bad"
    message='Invalid DP value'
    if [[ $invalid == triploid ]]; then message='Polyploid genotype'; fi
    for parser in generic auto; do
        out="$work/reject-depth-$invalid-$parser"
        status=0
        VCFTOOLS_NG_TEST_PARSER=$parser "$ng" --vcf "$bad" --threads 1 \
            "${stats[@]}" --out "$out" 2>"$out.stderr" || status=$?
        test "$status" -eq 1
        grep -Fq "$message" "$out.stderr"
        test ! -e "$out.ldepth"
    done
done

# Exercise both sides of the one/two digit shortcut in the same row,
# including leading zeroes, empty tokens and a final DP without a suffix.
# Two INT32_MAX values and a 3 give 32-bit sums 1 and 11, respectively.
compact="$work/compact.vcf"
awk 'BEGIN {OFS="\t"}
     /^#/ {print; next}
     {
        printf "chr1\t%d\t.\tA\tC\t30\tPASS\t.\tGT:DP:AD",$2
        for (i=1; i<=17; ++i) {
            v=($2*17+i)%100
            dp=(i%3==0 ? sprintf("%02d",v) : sprintf("%d",v))
            if (i==1) dp=""
            if (i==2) dp="."
            if (i==3) dp="000"
            if ($2==1) dp=(i<=2 ? "2147483647" : (i==3 ? "3" : "."))
            printf "\t%s:%s%s",(i%5 ? "0/1" : "1|."),dp,(i==17 ? "" : ":1,2")
        }
        print ""
     }' "$work/17.vcf" > "$compact"
if command -v "$bgzip" >/dev/null; then index_vcf "$compact"; fi
for mode in exact corrected; do
    flags=()
    expected=$'chr1\t1\t1\t11'
    if [[ $mode == corrected ]]; then
        flags=(--corrected-depth-arithmetic)
        expected=$'chr1\t1\t4294967297\t9223372028264841227'
    fi
    ref="$work/compact-$mode-generic"
    VCFTOOLS_NG_TEST_PARSER=generic "$ng" --vcf "$compact" --threads 1 \
        "${stats[@]}" "${flags[@]}" --out "$ref" 2>"$ref.stderr"
    test "$(sed -n '2p' "$ref.ldepth")" = "$expected"
    for kind in plain indexed-bgzf; do
        input=(--vcf "$compact")
        if [[ $kind == indexed-bgzf ]]; then
            test -e "$compact.gz" || continue
            input=(--gzvcf "$compact.gz")
        fi
        out="$work/compact-$mode-$kind"
        "$ng" "${input[@]}" --threads 4 "${stats[@]}" "${flags[@]}" --out "$out" 2>"$out.stderr"
        grep -Fxq "Selected backend: fast-site-stats-$kind" "$out.log"
        for suffix in frq.count ldepth ldepth.mean lmiss frq; do
            cmp "$ref.$suffix" "$out.$suffix"
        done
    done
done

# Five maximal DP values overflow even the checked 64-bit sum of squares.
awk 'BEGIN {FS=OFS="\t"}
     $1 !~ /^#/ && $2==96 {for (i=10; i<=14; ++i) $i="1/1:2147483647:0,1"}
     {print}' "$compact" >"$work/overflow.vcf"
for parser in generic auto; do
    out="$work/overflow-$parser"
    printf 'previous\n' >"$out.ldepth"
    status=0
    VCFTOOLS_NG_TEST_PARSER=$parser "$ng" --vcf "$work/overflow.vcf" --threads 1 \
        "${stats[@]}" --out "$out" 2>"$out.stderr" || status=$?
    test "$status" -eq 1
    grep -Fq 'Corrected site-depth sum of squares exceeds 64-bit range' "$out.stderr"
    printf 'previous\n' | cmp - "$out.ldepth"
    test ! -e "$out.frq.count"
done
