#!/usr/bin/env bash
# Run in a new private directory, with scripts stored separately.
set -euo pipefail
umask 077
scripts=$(dirname "$(realpath "$0")")
repo=$(realpath "${1:?repository root}")
data=$(realpath "${2:?directory containing subset.vcf.gz and subset.bcf}")
original=$(realpath "${3:?VCFtools 0.1.17 executable}")
test ! -e tests/golden
test ! -e pca-build
unset LD_LIBRARY_PATH PCA_ONLY PCA_NORM_CPU PCA_RAW_CPU
taskset -c 180 bash "$scripts/build-pca.sh"
taskset -c 180 bash "$scripts/noble-lapack.sh"
sha256sum --check --strict <<'LOCK'
bf8f26fce315fd6da62a3d893dfc45590a6cf027651066ef2aba1d7f9b3c60be  pca-build/noble/lib/liblapack.so.3
2d53e8f4b80518800b0eb89589add2ffb5f561111440dd13b23bfc481ce2be39  pca-build/noble/lib/libblas.so.3
LOCK
LD_LIBRARY_PATH="$PWD/pca-build/noble/lib" taskset -c 168-181 \
    bash "$scripts/regenerate.sh" "$repo" "$data" "$original" pca-build/vcftools-pca
