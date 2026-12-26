#!/usr/bin/env bash
# Regenerate the two 412-sample historical fixture sets. No original outputs
# are inferred from the candidate. All scientific files go under the archive.
set -euo pipefail
umask 077
export LC_ALL=C

mode=${1:?build REPO ARCHIVE SOURCE.vcf.gz or verify REPO ARCHIVE}
repo=$(cd "${2:?project root required}" && pwd)
archive=${3:?archive root required}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
jobs=${JOBS:-12}
[[ $jobs =~ ^[1-9][0-9]*$ ]] || exit 2
full=$repo/benchmarks/results/full-unified-v0142-ab/asset-validation.tsv
lock=$repo/benchmarks/results/v0114-real-filter-subset/baseline.lock.tsv
flags_lock=$repo/benchmarks/results/v0132-development-gate/environment.txt
main=tests/fixtures/osmanthus412.23chr_100k
flags=tests/fixtures/osmanthus412.flags.23chr_1k
plain=data/osmanthus412.subset.vcf

check_asset() {
    local key=$1 path=$2 expected_size=$3 expected_sha=$4
    local size actual status
    size=$(stat -c %s "$path")
    actual=$(sha256sum <"$path" | cut -d' ' -f1)
    status=PASS
    if [[ $expected_sha == NA ]]; then
        status=NEW
    elif [[ $expected_sha != "$actual" ||
            ( $expected_size != NA && $size != "$expected_size" ) ]]; then
        status=FAIL
    fi
    printf '%s\t%s\t%s\t%s\n' "$key" "$size" "$actual" "$status"
    [[ $status != FAIL ]]
}

verify_shapes() {
    local prefix=$1 per_chr=$2 format
    for format in bcf vcf.gz; do
        bcftools index -s "$prefix.$format" | awk -v n="$per_chr" '
            $1 != "chr"NR || $3 != n {exit 1}
            END {if (NR != 23) exit 1}'
        bcftools query -l "$prefix.$format" | awk 'END {exit NR != 412}'
    done
}

verify() (
    cd "$1"
    for key in plain bgzf bgzf_index bcf bcf_index; do
        case $key in
            plain) path=$plain ;;
            bgzf) path=$main.vcf.gz ;;
            bgzf_index) path=$main.vcf.gz.tbi ;;
            bcf) path=$main.bcf ;;
            bcf_index) path=$main.bcf.csi ;;
        esac
        size=$(awk -F '\t' -v k="${key}_bytes" '$1==k {print $2}' "$lock")
        sha=$(awk -F '\t' -v k="${key}_sha256" '$1==k {print $2}' "$lock")
        check_asset "$key" "$path" "$size" "$sha"
    done
    verify_shapes "$main" 100000
    bgzip -@ "$jobs" -dc "$main.vcf.gz" | cmp "$plain" -
    for ext in vcf bcf; do
        sha=$(awk -v f="${flags##*/}.$ext" '$2==f {print $1}' "$flags_lock")
        check_asset "flags.$ext" "$flags.$ext" NA "$sha"
    done
    # These three derived files do not have known historical hashes.
    for ext in vcf.gz vcf.gz.tbi bcf.csi; do
        check_asset "flags.$ext" "$flags.$ext" NA NA
    done
    verify_shapes "$flags" 1000
    bgzip -@ "$jobs" -dc "$flags.vcf.gz" | cmp "$flags.vcf" -
    bcftools view --no-version -Ov "$flags.bcf" | cmp "$flags.vcf" -
)

encode() {
    python3 "$here/restore-bgzf.py" -j "${3:-$jobs}" "$1" "$2"
}

index_pair() {
    local prefix=$1
    bcftools index --threads "$jobs" -t -o "$prefix.tmp.tbi" "$prefix.vcf.gz"
    bcftools index --threads "$jobs" -c -o "$prefix.tmp.csi" "$prefix.bcf"
    encode "$prefix.tmp.tbi" "$prefix.vcf.gz.tbi" 1
    encode "$prefix.tmp.csi" "$prefix.bcf.csi" 1
}

printf 'asset\tbytes\tsha256\tstatus\n'
if [[ $mode == verify ]]; then
    verify "$archive"
    exit
fi
[[ $mode == build ]] || exit 2
source_vcf=${4:?locked full BGZF VCF required}
[[ ! -e "$source_vcf.csi" && ! -L "$source_vcf.csi" ]] || exit 1
for key in bgzf bgzf_tbi; do
    path=$source_vcf
    if [[ $key == bgzf_tbi ]]; then path+=.tbi; fi
    size=$(awk -v k="$key" '$1==k {print $2}' "$full")
    sha=$(awk -v k="$key" '$1==k {print $3}' "$full")
    check_asset "source.$key" "$path" "$size" "$sha"
done
mkdir -- "$archive"
archive=$(realpath "$archive")
work=$(mktemp -d "$archive/.build.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/tests/fixtures" "$work/data"
export TMPDIR="$work"
tabix -H "$source_vcf" | awk '
    /^##bcftools_viewCommand=/ {next}
    /^##bcftools_/ {meta=meta $0 "\n"; next}
    /^##INFO=/ {tags=1}
    tags {body=body $0 "\n"; next}
    {print}
    END {printf "%s%s",meta,body}' >"$work/header"
cp "$work/header" "$work/$plain"
for ((n=1; n<=23; ++n)); do
    # head terminates the indexed reader after exactly 100,000 rows.
    status=0
    tabix "$source_vcf" "chr$n" | head -n 100000 >>"$work/$plain" || status=$?
    if ((status != 0 && status != 141)); then exit "$status"; fi
done
bcftools view --no-version --threads "$jobs" -Ob -o "$work/first.bcf" "$work/$plain"
# The old reheader serialized the internal IDX attributes in a different
# order than a direct VCF-to-BCF conversion. Both steps matter for exact bytes.
bcftools reheader -h "$work/header" -o "$work/second.bcf" "$work/first.bcf"
encode "$work/second.bcf" "$work/$main.bcf"
bcftools view --no-version --threads "$jobs" -Oz -o "$work/direct.vcf.gz" "$work/$main.bcf"
encode "$work/direct.vcf.gz" "$work/$main.vcf.gz"
index_pair "$work/$main"
# Keep the fixture generator's private tests/output workspace off the checkout.
cp "$repo/tests/create-flagged-fixture.sh" "$work/tests/"
BCFTOOLS=$(command -v bcftools) BGZIP=$(command -v bgzip) TABIX=$(command -v tabix) \
    RECORDS_PER_CONTIG=1000 WRITE_PLAIN_VCF=1 \
    bash "$work/tests/create-flagged-fixture.sh" "$work/$main.bcf" "$work/flags" >&2
mv "$work/flags.vcf" "$work/$flags.vcf"
encode "$work/flags.bcf" "$work/$flags.bcf"
encode "$work/flags.vcf.gz" "$work/$flags.vcf.gz"
index_pair "$work/$flags"
verify "$work"
mkdir -p "$archive/tests/fixtures" "$archive/data"
mv "$work/$plain" "$archive/$plain"
for ext in bcf bcf.csi vcf.gz vcf.gz.tbi; do
    mv "$work/$main.$ext" "$archive/$main.$ext"
    mv "$work/$flags.$ext" "$archive/$flags.$ext"
done
mv "$work/$flags.vcf" "$archive/$flags.vcf"
