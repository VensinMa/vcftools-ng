#!/usr/bin/env bash
# Sparse indexed reads must preserve POS-based selection and report the
# same input totals that the original full-region scan would have observed.
set -euo pipefail
ng=${1:?vcftools-ng executable required}
bcftools=${2:?bcftools executable required}
work=$(mktemp -d "${TMPDIR:-/tmp}/vcftools-ng-sparse.XXXXXX")
trap 'rm -rf -- "$work"' EXIT
export VCFTOOLS_NG_TEST_AVAILABLE_THREADS=8

# chr1 has 4096 regularly spaced rows, a duplicate at a tabix bin boundary,
# and POS=N+1. The deletion at 65505 overlaps both rows at 65537.
awk 'BEGIN {
    OFS="\t"
    print "##fileformat=VCFv4.2"
    print "##contig=<ID=chr1,length=131072>"
    print "##contig=<ID=empty,length=131072>"
    print "##contig=<ID=chr2,length=131072>"
    print "##contig=<ID=chr3,length=131072>"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    print "#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT","A","B","C"
    for (i=0; i<64; ++i) deletion=deletion "C"
    for (i=0; i<=4096; ++i) {
        p=1+i*32
        print "chr1",p,"a" p,(p==65505 ? deletion : "A"),"C",40,"PASS",".","GT","0/0","0/1","1/1"
        if (p==65537) print "chr1",p,"duplicate","A","G",40,"PASS",".","GT","1/1","0/1","./."
    }
    split("1 9 65537 65569 131073",pos," ")
    for (i=1; i<=5; ++i) print "chr2",pos[i],"b" pos[i],"C","G",40,"PASS",".","GT","1/1","0/0","1/1"
    for (i=1; i<=2; ++i) print "chr3",pos[i],"c" pos[i],"T","C",40,"PASS",".","GT","0/1","0/0","1/1"
}' > "$work/input.vcf"
"$bcftools" view --no-version -Oz -o "$work/input.vcf.gz" "$work/input.vcf"
"$bcftools" index --tbi "$work/input.vcf.gz"
"$bcftools" view --no-version -Ob -o "$work/input.bcf" "$work/input.vcf"
"$bcftools" index --csi "$work/input.bcf"

# Deliberately out of order. A repeated request must not duplicate a row.
cat > "$work/keep" <<'POS'
# CHROM POS
chr2 65569
chr1 131073
chr1 65537
ghost 1
chr2 1
chr3 1
chr1 1
chr1 65505
chr2 65537
chr1 65569
chr1 65537
chr1 65601
chr2 131073
chr1 65538
empty 1
POS
printf 'chr2\t1\nchr1\t65537\nchr1\t33\nghost\t9\n' > "$work/exclude"
printf 'chr1\t65538\nchr2\t2\n' > "$work/no-hit"
printf 'unknown\t1\nempty\t1\n' > "$work/unknown"
printf 'C\nA\n' > "$work/samples"
gzip -c "$work/keep" > "$work/keep.gz"
: > "$work/empty"
printf 'chr1\t65538\n' > "$work/overlap"

check_case() {
    local name=$1 indexed_total=$2 kept=$3 samples=$4
    shift 4
    local backend selected total prefix
    local args=(--counts --batch-size 128) suffix=frq.count
    if [[ $name != exclude && $name != counts ]]; then
        args=(--recode-vcf --recode-INFO-all --batch-size 3)
        suffix=recode.vcf
    fi
    # A stream visits all 4105 rows. Indexed --chr/--from-bp/--to-bp
    # bound the input before selection. Exclusions and thinning do not.
    for backend in stream indexed; do
        prefix="$work/$kind-$name-$backend"
        selected=stream
        total=4105
        if [[ $backend == indexed ]]; then
            selected=indexed-regions
            total=$indexed_total
        fi
        "$ng" "${input[@]}" --input-backend "$backend" --threads 8 \
            "${args[@]}" "$@" --out "$prefix"
        grep -Fxq "Selected backend: $selected" "$prefix.log"
        grep -Fxq "Selected samples: $samples" "$prefix.log"
        grep -Fxq "Total sites: $total" "$prefix.log"
        grep -Fxq "Kept sites: $kept" "$prefix.log"
        grep -Fxq "After filtering, kept $kept out of $total sites" "$prefix.log"
        if [[ $suffix == recode.vcf ]]; then
            test "$(awk '!/^#/ {++n} END {print n+0}' "$prefix.$suffix")" -eq "$kept"
        else
            test "$(wc -l < "$prefix.$suffix")" -eq "$((kept+1))"
        fi
    done
    cmp "$work/$kind-$name-stream.$suffix" "$work/$kind-$name-indexed.$suffix"
}

for kind in tbi bcf; do
    input=(--gzvcf "$work/input.vcf.gz")
    if [[ $kind == bcf ]]; then input=(--bcf "$work/input.bcf"); fi
    check_case counts 4105 12 3 --positions "$work/keep"
    check_case all 4105 12 3 --positions "$work/keep"
    check_case exclude 4105 4101 3 --exclude-positions "$work/exclude"
    check_case recode 4105 6 3 --positions "$work/keep" \
        --exclude-positions "$work/exclude" --not-chr chr2
    check_case combined 4105 6 2 --positions "$work/keep.gz" \
        --exclude-positions "$work/exclude" --not-chr chr2 --keep "$work/samples"
    check_case range 5 4 3 --positions "$work/keep" --chr chr1 \
        --from-bp 65537 --to-bp 65633
    check_case point 2 2 3 --positions "$work/keep" --chr chr1 \
        --from-bp 65537 --to-bp 65537
    check_case tail 1 1 3 --positions "$work/keep" --chr chr1 --from-bp 131073
    check_case thin 4105 8 3 --positions "$work/keep" --thin 64
    check_case no-hit 4105 0 3 --positions "$work/no-hit"
    # The deletion intersects this range, but no record starts within it.
    check_case overlap 0 0 3 --positions "$work/overlap" --chr chr1 \
        --from-bp 65538 --to-bp 65538
    check_case empty 4105 0 3 --positions "$work/empty" --not-chr chr2
    check_case no-list 4105 4100 3 --not-chr chr2
    check_case unknown 4105 0 3 --positions "$work/unknown"
    check_case absent 0 0 3 --positions "$work/keep" --chr ghost

    # Independent order and header checks guard against common-mode errors.
    awk '!/^#/ {print $3}' "$work/$kind-all-indexed.recode.vcf" | \
        cmp - <(printf '%s\n' a1 a65505 a65537 duplicate a65569 a65601 a131073 \
                              b1 b65537 b65569 b131073 c1)
    awk '!/^#/ {print $3}' "$work/$kind-thin-indexed.recode.vcf" | \
        cmp - <(printf '%s\n' a1 a65505 a65569 a131073 b1 b65537 b131073 c1)
    awk '/^#CHROM/ {print $10,$11,NF} !/^#/ {print $3}' \
        "$work/$kind-combined-indexed.recode.vcf" | \
        cmp - <(printf '%s\n' 'A C 11' a1 a65505 a65569 a65601 a131073 c1)
done

# Verify the optimization was exercised. Empty selection still has to
# count every owned row, including the duplicate and telomeric boundary.
grep -Fxq 'Indexed VCF positions rejected before FORMAT decoding: 4105' \
    "$work/tbi-empty-indexed.log"
grep -Fxq 'Indexed VCF positions rejected before FORMAT decoding: 4093' \
    "$work/tbi-all-indexed.log"

# Auto used to read a compressed position list with std::ifstream before
# falling back to HTSlib. Check both auto paths and both types of list.
gzip -c "$work/exclude" > "$work/exclude.gz"
for variant in vcf vcf.gz; do
    input=(--vcf "$work/input.vcf")
    if [[ $variant == vcf.gz ]]; then input=(--gzvcf "$work/input.vcf.gz"); fi
    "$ng" "${input[@]}" --threads 8 --positions "$work/keep.gz" --counts \
        --out "$work/auto-$variant"
    cmp "$work/tbi-counts-stream.frq.count" "$work/auto-$variant.frq.count"
    "$ng" "${input[@]}" --threads 8 --exclude-positions "$work/exclude.gz" \
        --counts --out "$work/auto-exclude-$variant"
    cmp "$work/tbi-exclude-stream.frq.count" "$work/auto-exclude-$variant.frq.count"
done

# Index damaged text without letting bcftools view parse it first. Even
# an unrequested row far from every requested position must be validated.
bgzip=${BGZIP:-$(dirname "$bcftools")/bgzip}
if [[ ! -x $bgzip ]]; then bgzip=bgzip; fi
if ! command -v "$bgzip" >/dev/null; then
    echo 'Skipping malformed TBI cases: bgzip unavailable' >&2
    exit 0
fi
for defect in genotype columns; do
    bad="$work/$defect.vcf.gz"
    awk -v defect="$defect" 'BEGIN {FS=OFS="\t"}
        $1=="chr1" && $2==98305 {
            if (defect=="genotype") $NF="0/x"
            else NF=NF-1
            ++changed
        }
        {print}
        END {if (changed!=1) exit 1}' "$work/input.vcf" | "$bgzip" -c > "$bad"
    "$bcftools" index --tbi "$bad"
    for backend in stream indexed; do
        out="$work/$defect-$backend"
        status=0
        printf 'previous result\n' > "$out.recode.vcf"
        "$ng" --gzvcf "$bad" --input-backend "$backend" --threads 8 \
            --positions "$work/keep" --exclude-positions "$work/exclude" \
            --not-chr chr2 --recode-vcf --recode-INFO-all --out "$out" \
            2>"$out.stderr" || status=$?
        test "$status" -eq 1
        if [[ $backend == indexed ]]; then
            grep -Fxq 'Selected backend: indexed-regions' "$out.log"
            grep -Fq 'Error: Could not parse indexed VCF record in shard' "$out.log"
        else
            grep -Fxq 'Selected backend: stream' "$out.log"
            grep -Fq 'Error: HTSlib reported a truncated, malformed, or unreadable' "$out.log"
        fi
        printf 'previous result\n' | cmp - "$out.recode.vcf"
        test -z "$(find "$work" -name '*.vcftools-ng.tmp.*' -print -quit)"
    done
done
