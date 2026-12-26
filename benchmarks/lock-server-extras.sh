#!/usr/bin/env bash
# New, explicit Original references for the raw 230k dataset only.
set -euo pipefail
umask 077
root=$(cd "$(dirname "$0")" && pwd)
src=${1:?Plain server subset VCF}
selectors=${2:?Verified sample lists}
vcftools=${3:?Path to VCFtools 0.1.17}
dest=${4:?New directory}
check() {
    local digest path
    digest=$(awk -v name="$2" '$2==name {print $1}' "$1")
    path=$3
    printf '%s  %s\n' "$digest" "$path" | sha256sum --check --strict
}
check "$root/results/epyc-20261226/inputs.sha256" subset.vcf "$src"
check "$root/results/workload-matrix-230k-v0130/fixtures/SHA256SUMS" \
    ./keep-50pct.samples.txt "$selectors/keep-50pct.samples.txt"
[[ $("$vcftools" --version 2>&1) == "VCFtools (0.1.17)" ]]
[[ $(sha256sum "$vcftools" | cut -d' ' -f1) == "$(cut -d' ' -f1 "$root/results/epyc-20261226/original.sha256")" ]]
mkdir -- "$dest"
filters=(--min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30
         --min-meanDP 7 --max-missing 0.9 --maf 0.1)
for case_id in W02_seven_filter_counts W06_keep_50pct_recode; do
    opts=(--counts)
    if [[ $case_id == W06* ]]; then
        opts=(--keep "$selectors/keep-50pct.samples.txt" --recode --recode-INFO-all)
    fi
    /usr/bin/time -v -o "$dest/$case_id.time" "$vcftools" --vcf "$src" \
        "${filters[@]}" "${opts[@]}" --out "$dest/$case_id" 2>"$dest/$case_id.stderr"
    grep -F 'out of a possible 230000 Sites' "$dest/$case_id.stderr"
done
(cd "$dest" && sha256sum W02_seven_filter_counts.frq.count W06_keep_50pct_recode.recode.vcf > SHA256SUMS)
