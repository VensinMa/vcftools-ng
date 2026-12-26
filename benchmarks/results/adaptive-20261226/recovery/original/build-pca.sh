#!/usr/bin/env bash
# Build the original 0.1.17 sources with the configure.ac --enable-pca feature.
set -euo pipefail
umask 077
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p pca-build
cd pca-build
archive=vcftools-v0.1.17.tar.gz
if [[ ! -f $archive ]]; then
    curl --fail --location --retry 2 --silent --show-error \
        https://github.com/vcftools/vcftools/archive/v0.1.17.tar.gz -o "$archive"
fi
# Bioconda vcftools-0.1.17-pl5321h077b44d_0 info/recipe/meta.yaml source.sha256.
echo "00b54fc7349179c2efbdab0e4dcb65a69e7b0ab0d0d29b59cc823140d0b40bff  $archive" | sha256sum --check --strict -
stage=$(mktemp -d build.XXXXXXXX)
tar -xzf "$archive" --strip-components=1 -C "$stage"
cd "$stage/src/cpp"
# These are the only two generated settings used by the C/C++ sources.
# Keep the original files unchanged and invoke the system compilers directly.
version=$(<../../.tarball-version)
[[ "$version" == 0.1.17 ]]
export TMPDIR=$PWD
gcc -O2 -c bgzf.c knetfile.c
for source in *.cpp; do
    g++ -std=c++14 -O2 -DHAVE_LIBLAPACK=1 '-DPACKAGE_VERSION="0.1.17"' -c "$source"
done
g++ -o vcftools ./*.o -llapack -lz
[[ $(./vcftools --version 2>&1) == 'VCFtools (0.1.17)' ]]
ldd ./vcftools | grep 'liblapack' | awk '{print $1}'
ln ./vcftools ../../../vcftools-pca
