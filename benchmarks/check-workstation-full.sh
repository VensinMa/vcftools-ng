#!/usr/bin/env bash
# Single full-file replay against retained Original output identity (no new oracle).
set -euo pipefail
umask 077
ng=${1:?Specify vcftools-ng}
input=${2:?Specify original BGZF input with TBI}
out=${3:?Specify a new output directory}
threads=${4:?Specify threads}
root=$(cd "$(dirname "$0")/.." && pwd)
lock=$root/benchmarks/results/full-unified-v0142-ab/asset-validation.tsv
if [[ -e "$input.csi" || -L "$input.csi" ]]; then
    echo "Unexpected CSI next to the TBI-locked input: $input.csi" >&2
    exit 1
fi
mkdir -- "$out"
check() {
    local asset=$1 path=$2 size sha
    read -r size sha < <(awk -v a="$asset" '$1==a{print $2,$3}' "$lock")
    [[ $(stat -Lc %s "$path") == "$size" ]]
    printf '%s  %s\n' "$sha" "$path" | sha256sum --check --strict
    printf '%s\t%s\t%s\tPASS\n' "$asset" "$size" "$sha" >> "$out/checks.tsv"
}
check bgzf "$input"
check bgzf_tbi "$input.tbi"
sha256sum "$ng" > "$out/binary.sha256"
export BLIS_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/usr/bin/time -v -o "$out/time.txt" \
    "$ng" --gzvcf "$input" --threads "$threads" \
    --min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30 \
    --min-meanDP 7 --max-missing 0.9 --maf 0.1 --recode-vcf --recode-INFO-all \
    --out "$out/full" 2>"$out/stderr.txt"
grep -Fxq "Effective threads: $threads" "$out/stderr.txt"
if (( threads > 1 )); then
    grep -Fxq 'Index type: TBI' "$out/stderr.txt"
    grep -Fxq 'Index used: yes' "$out/stderr.txt"
fi
grep -Fxq 'After filtering, kept 5425725 out of 11230392 sites' "$out/stderr.txt"
check bgzf_oracle "$out/full.recode.vcf"
# Only the candidate, and only after matching both bytes and full SHA-256.
rm -- "$out/full.recode.vcf"
