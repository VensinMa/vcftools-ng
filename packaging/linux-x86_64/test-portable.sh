#!/usr/bin/env bash
set -euo pipefail

repository_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
version=$(tr -d '[:space:]' <"$repository_root/VERSION")
archive=${1:-"$repository_root/dist/vcftools-ng-v${version}-linux-x86_64.tar.gz"}
checksum="${archive}.sha256"
archive_name=$(basename "$archive")
archive_directory=$(cd -- "$(dirname -- "$archive")" && pwd)

command -v docker >/dev/null 2>&1 || {
    echo "error: docker is required to test the portable archive" >&2
    exit 1
}
[[ -s "$archive" && -s "$checksum" ]] || {
    echo "error: archive or checksum is missing" >&2
    exit 1
}

(
    cd "$archive_directory"
    sha256sum -c "$(basename "$checksum")"
)

for image in centos:7 ubuntu:20.04; do
    docker run --rm -i \
        -e "ARCHIVE_NAME=$archive_name" \
        -v "$archive_directory:/dist:ro" \
        -v "$repository_root/tests/fixtures:/fixtures:ro" \
        -v "$repository_root/tests/golden:/golden:ro" \
        "$image" \
        bash -s <<'CONTAINER'
set -euo pipefail

unset LD_LIBRARY_PATH
mkdir -p /work
cd /work
tar -xzf "/dist/$ARCHIVE_NAME"
package_root="/work/${ARCHIVE_NAME%.tar.gz}"

version=$("$package_root/bin/vcftools-ng" --version)
printf '%s\n' "$version"
test "$ARCHIVE_NAME" = "vcftools-ng-v${version#vcftools-ng }-linux-x86_64.tar.gz"
for guide in README.md README.zh-CN.md; do
    grep -Fq "# $version " "$package_root/$guide"
    grep -Fq "/tree/v${version#vcftools-ng }" "$package_root/$guide"
    cmp "$package_root/$guide" "$package_root/share/doc/vcftools_ng/$guide"
done
test "$(find "$package_root/bin" -maxdepth 1 -type f | wc -l)" -eq 1
bcftools_version=$(
    "$package_root/libexec/bcftools.bin" --version | head -n 2
)
printf '%s\n' "$bcftools_version"
grep -Fqx 'bcftools 1.24' <<<"$bcftools_version"
grep -Fqx 'Using htslib 1.24' <<<"$bcftools_version"
env -u NO_COLOR CLICOLOR_FORCE=1 \
    "$package_root/bin/vcftools-ng" --help > /work/help.color
NO_COLOR=1 CLICOLOR_FORCE=1 \
    "$package_root/bin/vcftools-ng" --help > /work/help.plain
grep -Fq $'\033[1;36m' /work/help.color
grep -Fq 'QUICK EXAMPLES:' /work/help.plain
if grep -q $'\033\\[' /work/help.plain; then
    echo "error: NO_COLOR help contains ANSI escapes" >&2
    exit 1
fi
for binary in vcftools-ng.bin bcftools.bin; do
    ldd "$package_root/libexec/$binary" > "/work/$binary.ldd"
    if grep -q "not found" "/work/$binary.ldd"; then
        cat "/work/$binary.ldd" >&2
        exit 1
    fi
done
test -z "$(find "$package_root" -type f ! -perm -004 -print -quit)"
test -z "$(find "$package_root" -type d ! -perm -005 -print -quit)"

cp /fixtures/osmanthus412.flags.23chr_1k.vcf.gz /work/input.vcf.gz
"$package_root/bin/vcftools-ng" \
    --gzvcf /work/input.vcf.gz \
    --threads 4 \
    --keep-filtered q10 \
    --keep-filtered PASS \
    --remove-filtered Cluster \
    --keep-INFO Hotspot \
    --remove-INFO Artifact \
    --recode \
    --recode-INFO-all \
    --out /work/out

[[ ! -e /work/input.vcf.gz.csi && ! -e /work/input.vcf.gz.tbi ]]
[[ -s /work/out.log ]]
grep -Fqx 'Log format: vcftools-ng-text-v1' /work/out.log
grep -Fqx 'Exit status: success' /work/out.log
grep -Fqx 'Selected backend: fast-filter-recode-bgzf-blocks' /work/out.log
gzip -dc /work/out.recode.vcf.gz >/work/out.recode.vcf
cmp /golden/flags-site-info.recode.vcf /work/out.recode.vcf
# A selective read still needs a valid index and the packaged helper.
"$package_root/bin/vcftools-ng" --gzvcf /work/input.vcf.gz --chr chr1 --threads 4 \
    --keep-filtered q10 --keep-filtered PASS --remove-filtered Cluster \
    --keep-INFO Hotspot --remove-INFO Artifact --recode --recode-INFO-all \
    --out /work/region
[[ -s /work/input.vcf.gz.csi ]]
grep -Fqx 'Index build result: PASS' /work/region.log
grep -Fqx 'Index type: CSI' /work/region.log
grep -Fqx 'Index used: yes' /work/region.log
awk '/^#/ || $1 == "chr1"' /golden/flags-site-info.recode.vcf >/work/expected.vcf
gzip -dc /work/region.recode.vcf.gz | cmp /work/expected.vcf -
# The new small-budget reader must also work with just the bundled tools.
"$package_root/libexec/bcftools.bin" view --no-version -Ob -o /work/scan.bcf /work/input.vcf.gz
for n in 1 2 5 8; do
    "$package_root/bin/vcftools-ng" --bcf /work/scan.bcf --threads "$n" \
        --counts --freq --site-depth --site-mean-depth --missing-site \
        --out "/work/scan$n" 2>"/work/scan$n.stderr"
    grep -Fxq 'Exit status: success' "/work/scan$n.log"
    for suffix in frq frq.count ldepth ldepth.mean lmiss; do
        test -s "/work/scan$n.$suffix"
        cmp "/work/scan1.$suffix" "/work/scan$n.$suffix"
    done
done
# Old build headers must not compile the default CPU scheduler out of
# the portable binary. These containers run one job with no thread flag.
"$package_root/bin/vcftools-ng" --bcf /work/scan.bcf --counts \
    --out /work/default 2>/work/default.stderr
grep -Fxq 'Auto peers: 1' /work/default.log
grep -Fxq 'CPU group jobs: 1' /work/default.log
grep -Fxq 'CPU group explicit: 0' /work/default.log
cmp /work/scan1.frq.count /work/default.frq.count
test ! -e /work/scan.bcf.csi
printf 'PORTABLE_PASS %s\n' "$(
    . /etc/os-release
    printf '%s' "$PRETTY_NAME"
)"
CONTAINER
done
