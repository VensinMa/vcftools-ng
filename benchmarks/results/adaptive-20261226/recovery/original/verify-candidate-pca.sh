#!/usr/bin/env bash
# In the private recovery directory, check a separate frozen candidate against
# independently recovered, hash-locked original PCA outputs.
set -euo pipefail
umask 077
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=$(realpath "${1:?repository root}")
input=$(realpath "${2:?input directory}")
candidate=$(realpath "${3:?frozen candidate}")
hash() { sha256sum "$1" | cut -d' ' -f1; }
locked=f91fda0b300f85da06281c4a5a93a7922d9a7cb45fbe5206fbad01595579d35a
[[ $(hash "$candidate") == "$locked" ]]
[[ $(hash "$repo/tests/golden/SHA256SUMS") == 874044e30a8493c49188d46872203e4785d0b0f1f15d14628895d0ca6fb09ecf ]]
case_dir=$(mktemp -d candidate-pca.XXXXXXXX)
echo "$case_dir"
mkdir "$case_dir/lib"
ln -s "$PWD/pca-build/noble/lib/liblapack.so.3" "$case_dir/lib/libopenblas.so.0"
ln -s "$PWD/pca-build/noble/lib/libblas.so.3" "$case_dir/lib/libblas.so.3"
ln -s "$input/subset.bcf" "$case_dir/subset.bcf"
ln -s "$input/subset.bcf.csi" "$case_dir/subset.bcf.csi"
ln -s "$repo/tests/fixtures/population-a.txt" "$case_dir/population-a.txt"
cd "$case_dir"
sha256sum --check --strict <<'LOCK'
bf8f26fce315fd6da62a3d893dfc45590a6cf027651066ef2aba1d7f9b3c60be  lib/libopenblas.so.0
2d53e8f4b80518800b0eb89589add2ffb5f561111440dd13b23bfc481ce2be39  lib/libblas.so.3
58806ad5ab42d7ac2de15630649b919736a09561bec8badfa08ebd403a79f87f  population-a.txt
21088a00f48233d3d302948d59a103fa53e8902c1c43ad0df60170bfc40e2f50  subset.bcf
88d68dcc842450fd34b13999a90bc1605e439c9461e04f4f72ab718ebd6451e6  subset.bcf.csi
LOCK
printf 'mode\tthreads\tstatus\texit_code\tbytes\tlocked_sha256\toutput_sha256\tcandidate_sha256\tdgeev_binding\n' > report.tsv
for mode in pca pca-no-norm; do
    cores=166-181
    threads=16
    if [[ $mode == pca-no-norm ]]; then cores=174-181; threads=8; fi
    artifact=v010-$mode.pca
    expected=$(awk -v file="tests/golden/$artifact" '$2==file {print $1}' "$repo/tests/golden/SHA256SUMS")
    [[ $(hash "../tests/golden/$artifact") == "$expected" ]]
    taskset -c "$cores" env LD_LIBRARY_PATH="$PWD/lib" LD_DEBUG=libs,bindings LD_DEBUG_OUTPUT="$mode-loader" \
        "$candidate" --bcf subset.bcf --threads "$threads" --keep population-a.txt \
        --max-missing 1 --thin 100000 "--$mode" --out "$mode" > "$mode.stdout" 2> "$mode.stderr"
    grep -Fxq "Effective threads: $threads" "$mode.log"
    grep -Fq "calling init: $PWD/lib/libopenblas.so.0" "$mode-loader".*
    grep -Fq "calling init: $PWD/lib/libblas.so.3" "$mode-loader".*
    grep -F "binding file $PWD/lib/libopenblas.so.0" "$mode-loader".* | grep -F 'dgeev_' > "$mode-binding.log"
    actual=$(hash "$mode.pca")
    [[ "$actual" == "$expected" ]]
    cmp "../tests/golden/$artifact" "$mode.pca"
    printf '%s\t%s\tPASS\t0\t%s\t%s\t%s\t%s\t%s\n' "$mode" "$threads" "$(stat -c %s "$mode.pca")" "$expected" "$actual" "$locked" 'LAPACK-3.12.0' | tee -a report.tsv
done
[[ $(hash "$candidate") == "$locked" ]]
