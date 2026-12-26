#!/usr/bin/env bash
set -euo pipefail
ng=${1:?vcftools-ng executable required}
previous=${2:-}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-mask-spans.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=4

cat >"$work/header" <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##FILTER=<ID=q10,Description="Low quality">
##FILTER=<ID=Cluster,Description="Cluster">
##INFO=<ID=K,Number=1,Type=String,Description="Site label">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	A	B	C	D	E	F
VCF
cat "$work/header" - >"$work/input.vcf" <<'VCF'
chr1	1	.	A	C	40	PASS	K=first	GT:DP:GQ	1:8:9	1/1:8:20	0|1:8:10	0/0:8:30	0/1:8:40	1|0:8:20
chr1	2	.	A	C	20	PASS	K=adjacent	GT:DP:FT	0/1:5:PASS	./1:6:.	1|1:4:PASS	0:6:bad	1/1:31:.	0/0:5:.
chr1	3	.	A	C	40	.	K=last	GT:GQ	0|.:40	.:15	./.:10	0/0:12	1:11	1|0
chr1	4	.	A	C,G,T,AA,AC,AG,AT,CA,CC,CG	40	PASS	K=all	GT:GQ	10/1:2	1|10:3	1:4	.:.	./.:5	10/10:6
chr1	5	.	A	C	40	PASS	K=late	GQ:GT	4:0/1	20:0|1	8:1	.:.	30:1/1	2:1|1
chr1	6	.	A	C	40	q10;Cluster	K=sort	GT:GQ	0:1	0/0:20	1:3	0/1:11	0/0:12	0/1:.
chr1	7	.	A	C	40	PASS	.	DP	1	.	3	5	2	4
chr1	8	.	A	C	40	PASS	K=unchanged	GT	.	1	0/0	1|.	0/1	./.
VCF
cat "$work/header" - >"$work/all.vcf" <<'VCF'
chr1	1	.	A	C	40	PASS	K=first	GT:DP:GQ	./.:8:9	1/1:8:20	0|1:8:10	0/0:8:30	0/1:8:40	1|0:8:20
chr1	2	.	A	C	20	PASS	K=adjacent	GT:DP:FT	0/1:5:PASS	./1:6:.	./.:4:PASS	./.:6:bad	./.:31:.	0/0:5:.
chr1	3	.	A	C	40	.	K=last	GT:GQ	0|.:40	.:15	./.:10	0/0:12	1:11	./.
chr1	4	.	A	C,G,T,AA,AC,AG,AT,CA,CC,CG	40	PASS	K=all	GT:GQ	./.:2	./.:3	./.:4	./.:.	./.:5	./.:6
chr1	5	.	A	C	40	PASS	K=late	GQ:GT	4:./.	20:0|1	8:./.	.:./.	30:1/1	2:./.
chr1	6	.	A	C	40	Cluster;q10	K=sort	GT:GQ	./.:1	0/0:20	./.:3	0/1:11	0/0:12	./.:.
chr1	7	.	A	C	40	PASS	.	DP	1	.	3	5	2	4
chr1	8	.	A	C	40	PASS	K=unchanged	GT	.	1	0/0	1|.	0/1	./.
VCF
gzip -c "$work/input.vcf" >"$work/input.vcf.gz"
printf 'F\nA\nC\n' >"$work/keep"
cut -f1-10,12,15 "$work/all.vcf" >"$work/subset.vcf"
awk 'BEGIN {OFS="\t"} !/^#/ {$8="."} {print}' "$work/all.vcf" >"$work/clear.vcf"
# Only site 1 passes the seven production filters. Ten of eleven alleles
# are called after masking its first haploid sample.
awk '/^#/ || $2==1' "$work/all.vcf" >"$work/seven.vcf"

for mode in all subset clear seven; do
    args=(--recode-vcf --minGQ 10 --minDP 5 --maxDP 30 --remove-filtered-geno bad)
    if [[ $mode == seven ]]; then
        args=(--recode-vcf --min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30
              --min-meanDP 7 --max-missing 0.9 --maf 0.1)
    fi
    if [[ $mode != clear ]]; then args+=(--recode-INFO-all); fi
    if [[ $mode == subset ]]; then args+=(--keep "$work/keep"); fi
    for access in pread mmap; do
        prefix="$work/$mode-$access"
        VCFTOOLS_NG_TEST_PLAIN_ACCESS="$access" "$ng" --vcf "$work/input.vcf" \
            --threads 4 "${args[@]}" --out "$prefix"
        grep -Fxq 'Selected backend: fast-filter-recode-plain' "$prefix.log"
        if [[ $access == mmap ]]; then
            grep -Fq 'zero-copy mapped aligned ranges' "$prefix.log"
        else
            grep -Fq 'fused aligned byte ranges' "$prefix.log"
        fi
        cmp "$work/$mode.vcf" "$prefix.recode.vcf"
    done
    # Ordinary gzip uses the sample-by-sample reconstruction path. Keeping
    # every sample explicitly would be normalized to an empty selection.
    if [[ $mode != subset ]]; then
        "$ng" --gzvcf "$work/input.vcf.gz" --threads 1 "${args[@]}" --out "$work/$mode-gz"
        cmp "$work/$mode.vcf" "$work/$mode-gz.recode.vcf"
    fi
    if [[ -n $previous ]]; then
        "$previous" --vcf "$work/input.vcf" --threads 1 "${args[@]}" --out "$work/$mode-prev"
        cmp "$work/$mode.vcf" "$work/$mode-prev.recode.vcf"
    fi
done

# GT/DP/GQ positions determine eligibility independently of suffix fields.
# Check both DP positions, truncated sample values and the FT fallback.
awk 'BEGIN {OFS="\t"}
    /^#CHROM/ {
        print "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">"
        print "##FORMAT=<ID=X,Number=1,Type=String,Description=\"Trailing value\">"
        print "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">"
        print "##FORMAT=<ID=RNC,Number=1,Type=String,Description=\"Reason\">"
    }
    /^#/ { print }
    END {
        print "chr1",1,".","C","T",40,"PASS",".","GT:DP:AD:GQ:X","0|1:8:4,4:8:q","1:8:0,8:20:.","0/1:.:.:17:X","./.","1/1:8:0,8:22","0/1:5:."
        print "chr1",2,".","C","T",40,"PASS",".","GT:AD:DP:GQ","0|0:.:8:7","0/1:.:9:30","0/1:.:4:27","./.:.:.:.","0:1,0:1","0/0:."
        print "chr1",3,".","C","T",40,"PASS",".","GT:DP:FT:GQ:X","0/1:7:bad:15:y","0/1:9:.:17:y","0/1:2:.:9:.","0/0:7:PASS:20:.","0/1:.:.:.:.","0/1:7:.:30:x"
        # Four delimiters fit in the first 16 bytes, but FT is farther away.
        sample="0/1:8:4,4:25:9,0,9:.:"
        print "chr1",4,".","C","T",40,"PASS",".","GT:DP:AD:GQ:PL:RNC:FT",sample "bad",sample "PASS",sample ".",sample "PASS",sample ".",sample "PASS"
    }' "$work/header" >"$work/layouts.vcf"
for parser in generic auto; do
    VCFTOOLS_NG_TEST_PARSER="$parser" "$ng" --vcf "$work/layouts.vcf" --threads 4 \
        --minGQ 10 --minDP 5 --remove-filtered-geno bad --recode-vcf \
        --recode-INFO-all --counts --out "$work/$parser"
done
cmp "$work/generic.frq.count" "$work/auto.frq.count"
cmp "$work/generic.recode.vcf" "$work/auto.recode.vcf"
awk -F '\t' '!/^#/ && $2==4 {
    ok=($10=="./.:8:4,4:25:9,0,9:.:bad" && $11=="0/1:8:4,4:25:9,0,9:.:PASS")
} END {exit !ok}' "$work/auto.recode.vcf"

# Both field selectors share the numeric parser. Check short DP tokens
# independently using the depth sum and sum of squares.
cat "$work/header" - >"$work/digits.vcf" <<'VCF'
chr1	1	.	C	T	40	PASS	.	GT:DP	0/1:00	0/1:09	0/1:10	0/1:99	0/1:-0	0/1:.
VCF
"$ng" --vcf "$work/digits.vcf" --threads 1 --site-depth --out "$work/digits"
printf 'CHROM\tPOS\tSUM_DEPTH\tSUMSQ_DEPTH\nchr1\t1\t118\t9982\n' | cmp - "$work/digits.ldepth"

# Samples at and around the 16-byte boundary. Slide DP and GQ past each
# edge, with both supported layouts, then check more than one shard.
awk 'BEGIN {OFS="\t"}
    /^#/ { sub("length=100>", "length=1600>"); print }
    END {
        for (p=1; p<=1600; ++p) {
            second=(p%2)
            fmt=(second ? "GT:DP:AD:GQ:X" : "GT:AD:DP:GQ:X")
            printf "chr1\t%d\t.\tC\tT\t40\tPASS\t.\t%s",p,fmt
            for (i=1; i<=6; ++i) {
                v=(p+i)%10
                gt=(v==0 ? "1" : v==1 ? "./1" : v==2 ? "0|1" : "1/1")
                a=sprintf("%0*d,1",1+int(p/2)%14,i)
                dp=(v==3 ? "." : v==4 ? "09" : v==5 ? "0" : v==6 ? "2147483647" : v==7 ? "-1" : 1+(p+i)%45)
                gq=(v==2 ? "." : v==3 ? "0" : v==6 ? "09" : (p+7*i)%102)
                mid=(second ? dp ":" a : a ":" dp)
                printf "\t%s:%s:%s:%s",gt,mid,gq,substr("ABCDEFG",1,1+i)
            }
            print ""
        }
    }' "$work/layouts.vcf" >"$work/edges.vcf"
edge_args=(--threads 4 --minGQ 10 --minDP 5 --recode-vcf --recode-INFO-all --counts)
for parser in generic auto; do
    VCFTOOLS_NG_TEST_PLAIN_SHARD_BYTES=8192 VCFTOOLS_NG_TEST_PARSER="$parser" \
        "$ng" --vcf "$work/edges.vcf" "${edge_args[@]}" --out "$work/edge-$parser"
done
for suffix in frq.count recode.vcf; do
    cmp "$work/edge-generic.$suffix" "$work/edge-auto.$suffix"
done
if [[ -n $previous ]]; then
    "$previous" --vcf "$work/edges.vcf" "${edge_args[@]}" --out "$work/edge-prev"
    cmp "$work/edge-prev.frq.count" "$work/edge-auto.frq.count"
    cmp "$work/edge-prev.recode.vcf" "$work/edge-auto.recode.vcf"
fi

# Non-digit suffixes, bad signs and overflowing integers must not turn into
# an apparently valid short value, even when a long trailing field is present.
for bad in 1x +1 2147483648 -2147483649; do
    for target in DP GQ; do
        awk -v bad="$bad" -v target="$target" 'BEGIN {FS=OFS="\t"}
             /^#/ {print;next}
             $2==1 {
                 $NF=(target=="DP" ? "0/1:" bad ":2,3:11:abcdefgh" : "0/1:8:2,3:" bad ":abcdefgh")
                 print
             }' "$work/edges.vcf" >"$work/bad.vcf"
        status=0
        "$ng" --vcf "$work/bad.vcf" "${edge_args[@]}" --out "$work/reject" \
            2>"$work/reject.stderr" || status=$?
        test "$status" -eq 1
        grep -Fq 'Invalid DP value in VCF record' "$work/reject.stderr"
        test ! -e "$work/reject.recode.vcf"
        test ! -e "$work/reject.frq.count"
    done
done
