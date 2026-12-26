#!/usr/bin/env bash
# Explicit, one-off VCFtools run for a NEW local dataset. Never reuse an output dir.
set -euo pipefail
umask 077
data=${1:?Directory created by prepare-workstation-subset.sh}
dest=${2:?New oracle directory}
original=${3:?Path to the VCFtools 0.1.17 executable}
[[ $("$original" --version 2>&1) == "VCFtools (0.1.17)" ]]
if [[ -e "$data/subset.vcf.gz.csi" || -L "$data/subset.vcf.gz.csi" ]]; then
    echo "Unexpected CSI next to the TBI-locked input: $data/subset.vcf.gz.csi" >&2
    exit 1
fi
(cd "$data" && sha256sum --check --strict SHA256SUMS)
mkdir -- "$dest"
cp "$data/SHA256SUMS" "$dest/inputs.sha256"
sha256sum "$original" > "$dest/original.sha256"
filters=(--min-alleles 2 --max-alleles 2 --minGQ 10 --minQ 30
         --min-meanDP 7 --max-missing 0.9 --maf 0.1)
printf 'format\tworkload\twall_s\tuser_s\tsystem_s\tcpu\tpeak_rss_kib\n' > "$dest/original.tsv"
for format in gzvcf vcf bcf; do
    ext=$format
    if [[ $format == gzvcf ]]; then ext=vcf.gz; fi
    for work in counts recode; do
        args=(--counts)
        if [[ $work == recode ]]; then
            args=("${filters[@]}" --recode --recode-INFO-all)
        fi
        /usr/bin/time -a -o "$dest/original.tsv" \
            -f "$format\t$work\t%e\t%U\t%S\t%P\t%M" \
            "$original" "--$format" "$data/subset.$ext" "${args[@]}" \
            --out "$dest/$format-$work" > "$dest/$format-$work.stdout" \
            2> "$dest/$format-$work.stderr"
        tail -n 1 "$dest/original.tsv"
    done
done
(
    cd "$dest"
    sha256sum ./*.frq.count ./*.recode.vcf original.tsv inputs.sha256 original.sha256 > SHA256SUMS
)
