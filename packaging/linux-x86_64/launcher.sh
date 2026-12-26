#!/bin/sh
set -eu

package_root=$(CDPATH='' cd -- "$(dirname -- "$0")/.." && pwd)
LD_LIBRARY_PATH="${package_root}/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
VCFTOOLS_NG_BCFTOOLS="${package_root}/libexec/bcftools.bin"
export LD_LIBRARY_PATH VCFTOOLS_NG_BCFTOOLS
# The portable package links LAPACK directly for dependency collection.
# Set limits before exec, so BLAS constructors also observe them.
export OPENBLAS_NUM_THREADS=1 BLIS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

exec "${package_root}/libexec/vcftools-ng.bin" "$@"
