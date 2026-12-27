#!/usr/bin/env bash
# Use a literal oracle. Comparing two HTSlib readers misses normalization
# shared by both (in particular moving PASS to the start of the header).
set -euo pipefail
ng=${1:?vcftools-ng required}
bcftools=${2:?bcftools required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-header.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
printf 'D\nB\n' > "$work/keep"
printf 'C\nA\n' > "$work/remove"
bgzip=${BGZIP:-$(dirname "$bcftools")/bgzip}
if [[ ! -x $bgzip ]]; then bgzip=bgzip; fi

for pass in explicit absent; do
    file="$work/$pass.vcf"
    {
        printf '%s\n' '##fileformat=VCFv4.2'
        printf '%s\n' '##FILTER=<ID=MONOALLELIC,Description="Single allele, check calls">'
        if [[ $pass == explicit ]]; then
            printf '%s\n' '##FILTER=<ID=PASS,Description="All filters passed">'
        fi
        printf '%s\n' '##contig=<ID=chr1,length=100>'
        printf '%s\n' '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
        printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n'
        printf 'chr1\t7\t.\tAA\tA,AAA\t50\tPASS\t.\tGT\t0/0\t1/2\t./.\t2/2\n'
        printf 'chr1\t9\t.\tC\tG\t60\tMONOALLELIC\t.\tGT\t1/1\t0/1\t./.\t0/0\n'
    } > "$file"
    cut -f1-9,11,13 "$file" > "$work/expected"
    opts=(--threads 4 --recode-INFO-all --no-log-file)
    for backend in stream auto; do
        "$ng" --vcf "$file" "${opts[@]}" --input-backend "$backend" \
            --keep "$work/keep" --recode-vcf --out "$work/$backend"
        cmp "$work/expected" "$work/$backend.recode.vcf"
    done
    "$ng" --vcf "$file" "${opts[@]}" --input-backend stream \
        --recode --stdout > "$work/stdout.vcf"
    cmp "$file" "$work/stdout.vcf"
    gzip -c "$file" > "$work/ordinary.gz"
    "$ng" --gzvcf "$work/ordinary.gz" "${opts[@]}" --input-backend stream \
        --remove "$work/remove" --recode --out "$work/gzip"
    gzip -dc "$work/gzip.recode.vcf.gz" | cmp "$work/expected" -
    if command -v "$bgzip" >/dev/null; then
        "$bgzip" -c "$file" > "$file.gz"
        "$bcftools" index --tbi "$file.gz"
        for selection in keep remove; do
            "$ng" --gzvcf "$file.gz" "${opts[@]}" --input-backend indexed \
                "--$selection" "$work/$selection" --counts --recode-vcf --out "$work/$selection-out"
            cmp "$work/expected" "$work/$selection-out.recode.vcf"
        done
    fi
done
