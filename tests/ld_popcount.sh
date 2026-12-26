#!/usr/bin/env bash
set -euo pipefail

ng=${1:?vcftools-ng executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-ld-popcount.XXXXXX")
trap 'rm -rf -- "$work"' EXIT

# Exercise partial and full 64-bit words, including the first bit of word 2.
# Each contig crosses a 64-left-site output block boundary.
for n in 63 64 65; do
    input="$work/$n.vcf"
    awk -v n="$n" 'BEGIN {
        print "##fileformat=VCFv4.2"
        print "##contig=<ID=chr1,length=100>"
        print "##contig=<ID=chr2,length=100>"
        print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
        printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        for (i=1; i<=n; ++i) printf "\tS%d",i
        print ""
        split("0/0 0/1 1/1 1|0 0|0 1|1 ./. ./1 0|.", gt, " ")
        for (c=1; c<=2; ++c) {
            for (p=1; p<=70; ++p) {
                printf "chr%d\t%d\t.\tA\tC\t30\tPASS\t.\tGT",c,p
                for (i=1; i<=n; ++i) {
                    call=gt[1+((p*i+int(i/3)+c)%9)]
                    if (p<=2 || p==5) call=gt[1+(i%3)]
                    if (p==3) call="./."
                    if (p==4) call="0/0"
                    if (p==5 && i==n) call="0/."
                    printf "\t%s",call
                }
                print ""
            }
        }
    }' > "$input"

    for mode in all threshold; do
        args=(--vcf "$input" --geno-r2 --ld-window 9)
        if [[ $mode == threshold ]]; then
            args+=(--min-r2 0.99)
        fi
        ref="$work/$n-$mode-reference"
        VCFTOOLS_NG_TEST_LD_GENERIC=1 "$ng" "${args[@]}" --threads 1 \
            --out "$ref" 2>"$ref.stderr"
        grep -Fxq 'LD bit counts: generic' "$ref.stderr"
        # Check independent counts too: the two implementations share their
        # equations, so matching each other alone would not detect a lost bit.
        awk -v n="$n" -v mode="$mode" '
            NR == 1 {next}
            $2 == 1 && $3 == 2 && $4 == n && $5 == 1 {++identical}
            $2 == 1 && $3 == 3 && $4 == 0 {++missing}
            $2 == 1 && $3 == 4 && $4 == n {++constant}
            $2 == 1 && $3 == 5 && $4 == n-1 && $5 == 1 {++partial}
            END {
                want = mode == "all" ? 2 : 0
                if (identical != 2 || partial != 2 ||
                    missing+0 != want || constant+0 != want) exit 1
            }' "$ref.geno.ld"
        for threads in 1 4; do
            out="$work/$n-$mode-t$threads"
            VCFTOOLS_NG_TEST_LD_GENERIC=0 "$ng" "${args[@]}" --threads "$threads" \
                --out "$out" 2>"$out.stderr"
            grep -Exq 'LD bit counts: (popcnt|generic)' "$out.stderr"
            if [[ ${VCFTOOLS_NG_TEST_EXPECT_POPCNT:-0} == 1 ]]; then
                grep -Fxq 'LD bit counts: popcnt' "$out.stderr"
            fi
            cmp "$ref.geno.ld" "$out.geno.ld"
        done
    done
done
