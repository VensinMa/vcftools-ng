#!/usr/bin/env bash
set -euo pipefail

ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-contig-end.XXXXXX")
trap 'rm -r -- "$work"' EXIT

# Each contig has a telomeric POS=N+1. The deletion spans multiple
# windows and must only be counted in the window containing its start.
cat >"$work/input.vcf" <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100>
##contig=<ID=chr2,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	1	.	A	G	30	PASS	.	GT	0/1
chr1	50	.	AAAAAAAAAA	A	30	PASS	.	GT	1/1
chr1	100	.	C	A	30	PASS	.	GT	0/0
chr1	101	.	C	G	30	PASS	.	GT	1/1
chr2	1	.	G	A	30	PASS	.	GT	0/1
chr2	101	.	T	A	30	PASS	.	GT	1/1
VCF

# Complete --counts output from VCFtools 0.1.17.
cat >"$work/expected.frq.count" <<'COUNTS'
CHROM	POS	N_ALLELES	N_CHR	{ALLELE:COUNT}
chr1	1	2	2	A:1	G:1
chr1	50	2	2	AAAAAAAAAA:0	A:2
chr1	100	2	2	C:2	A:0
chr1	101	2	2	C:0	G:2
chr2	1	2	2	G:1	A:1
chr2	101	2	2	T:0	A:2
COUNTS

for type in tbi csi; do
    input="$work/$type.vcf.gz"
    "$bcftools" view --no-version -Oz -o "$input" "$work/input.vcf"
    "$bcftools" index "--$type" "$input"
    for threads in 1 2 3 8 16; do
        prefix="$work/$type-$threads"
        # Exercise automatic indexed dispatch even on small CI runners.
        VCFTOOLS_NG_TEST_AVAILABLE_THREADS=16 \
            "$ng" --gzvcf "$input" --threads "$threads" --counts --out "$prefix"
        if ((threads == 1)); then
            grep -Fxq 'Selected backend: fast-counts-bgzf' "$prefix.log"
        else
            grep -Fxq 'Selected backend: fast-counts-indexed-bgzf' "$prefix.log"
        fi
        diff -u "$work/expected.frq.count" "$prefix.frq.count"
    done
    # Run without a simulated CPU set as well. A valid single sidecar may
    # be checked during automatic placement. A second, broken sidecar must
    # still be diagnosed and preserved, even when the other one is valid.
    "$ng" --gzvcf "$input" --counts --out "$work/$type-auto"
    cmp "$work/expected.frq.count" "$work/$type-auto.frq.count"
    other=csi
    if [[ "$type" == csi ]]; then
        other=tbi
    fi
    printf 'bad index\n' > "$input.$other"
    "$ng" --gzvcf "$input" --counts --out "$work/$type-both"
    cmp "$work/expected.frq.count" "$work/$type-both.frq.count"
    grep -Fxq 'bad index' "$input.$other"
    if grep -q '^Index probe: reused' "$work/$type-both.log"; then
        echo "A pair of sidecars reused single-index validation" >&2
        exit 1
    fi
    rm -- "$input.$other"
done

# An open-ended query can start at the telomeric site itself. Its zero-based
# start equals the declared contig length, but the range still owns one site.
"$bcftools" view --no-version -Ob -o "$work/input.bcf" "$work/input.vcf"
"$bcftools" index --csi "$work/input.bcf"
awk 'NR==1 || ($1=="chr1" && $2==101)' "$work/expected.frq.count" >"$work/tail.expected"
for type in tbi csi bcf; do
    input=(--gzvcf "$work/$type.vcf.gz")
    if [[ $type == bcf ]]; then input=(--bcf "$work/input.bcf"); fi
    prefix="$work/tail-$type"
    for backend in stream indexed; do
        VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8 \
            "$ng" "${input[@]}" --input-backend "$backend" --threads 8 \
            --chr chr1 --from-bp 101 --counts --out "$prefix-$backend"
    done
    grep -Fxq 'Selected backend: stream' "$prefix-stream.log"
    grep -Fxq 'Selected backend: indexed-regions' "$prefix-indexed.log"
    diff -u "$work/tail.expected" "$prefix-stream.frq.count"
    diff -u "$prefix-stream.frq.count" "$prefix-indexed.frq.count"
done

# A worker error must wake the ordered reader and all blocked producers.
# Leave most windows empty, then fail after several valid shards.
awk 'BEGIN { OFS="\t" }
    /^#/ { sub("length=100>", "length=10000000>"); print; next }
    !written++ {
        for (i=1; i<=32; ++i)
            print "chr1",i*300000,".","A","C",30,"PASS",".","GT",(i==21?"0/1/1":"0/1")
    }' "$work/input.vcf" > "$work/reject.vcf"
"$bcftools" view --no-version -Oz -o "$work/reject.vcf.gz" "$work/reject.vcf"
"$bcftools" index --tbi "$work/reject.vcf.gz"
printf 'preserve\n' > "$work/reject.frq.count"
if VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8 "$ng" --gzvcf "$work/reject.vcf.gz" \
    --threads 8 --counts --out "$work/reject" 2>"$work/reject.stderr"; then
    echo "unexpected acceptance of a polyploid genotype" >&2
    exit 1
fi
grep -Fq 'Polyploid genotype' "$work/reject.stderr"
grep -Fxq 'preserve' "$work/reject.frq.count"
test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
