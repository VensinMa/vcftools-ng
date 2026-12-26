#!/usr/bin/env bash
# Recreate a separate, unannotated subset without changing any legacy locks.
set -euo pipefail
umask 077
source_vcf=${1:?Specify the original 412-sample .vcf.gz}
out=${2:?Specify a new output directory}
per_contig=${3:-10000}
[[ $per_contig =~ ^[1-9][0-9]*$ ]] || exit 2
root=$(cd "$(dirname "$0")/.." && pwd)
lock=$root/benchmarks/results/full-unified-v0142-ab/asset-validation.tsv
if [[ -e "$source_vcf.csi" || -L "$source_vcf.csi" ]]; then
    echo "Unexpected CSI next to the TBI-locked input: $source_vcf.csi" >&2
    exit 1
fi
for asset in bgzf bgzf_tbi; do
    file=$source_vcf
    if [[ $asset == bgzf_tbi ]]; then file+=.tbi; fi
    expected=$(awk -v a="$asset" '$1==a{print $3}' "$lock")
    printf '%s  %s\n' "$expected" "$file" | sha256sum --check --strict
done
mkdir -- "$out"
p=$out/subset
tabix -H "$source_vcf" > "$p.vcf"
test "$(awk -F '\t' '$1=="#CHROM" {print NF-9}' "$p.vcf")" = 412
for ((n=1; n<=23; ++n)); do
    # head closes the pipe deliberately. Accept SIGPIPE only after checking
    # the producer status and verify all per-contig counts from the new TBI.
    status=0
    tabix "$source_vcf" "chr$n" | head -n "$per_contig" >> "$p.vcf" || status=$?
    if ((status != 0 && status != 141)); then exit "$status"; fi
done
bgzip -@ 12 -c "$p.vcf" > "$p.vcf.gz"
tabix -p vcf "$p.vcf.gz"
bcftools view --no-version --threads 12 -Ob -o "$p.bcf" "$p.vcf.gz"
bcftools index --threads 12 "$p.bcf"
for ext in vcf.gz bcf; do
    bcftools index -s "$p.$ext" > "$out/counts.$ext.tsv"
    awk -v n="$per_contig" '$1!="chr"NR || $3!=n {exit 1} END {if(NR!=23)exit 1}' \
        "$out/counts.$ext.tsv"
done
(
    cd "$out"
    bcftools --version > versions.txt
    bgzip --version >> versions.txt
    sha256sum subset.* > SHA256SUMS
)
