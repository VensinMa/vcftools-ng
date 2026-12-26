#!/usr/bin/env bash
# Usage: taskset -c 168-181 bash regenerate.sh REPOSITORY REBUILT_2300K VCFTOOLS [PCA_BINARY]
# Run in a private working directory. No output is written in the source tree.
set -euo pipefail
umask 077
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=$(realpath "${1:?repository root}")
data=$(realpath "${2:?input directory}")
original=$(realpath "${3:?VCFtools 0.1.17 binary}")
pca=${4:-}
if [[ -n "$pca" ]]; then
    pca=$(realpath "$pca")
    [[ "$pca" -ef pca-build/vcftools-pca ]]
    [[ $("$pca" --version 2>&1) == 'VCFtools (0.1.17)' ]]
fi
golden=$repo/tests/golden/SHA256SUMS
locked=8950bcdc1900e6c86df93c39502d46752ec5bdaa01426b86f56cbe94c14fae15
hash() { sha256sum "$1" | cut -d' ' -f1; }
[[ $(hash "$original") == "$locked" && $("$original" --version 2>&1) == 'VCFtools (0.1.17)' ]]
[[ $(hash "$golden") == 874044e30a8493c49188d46872203e4785d0b0f1f15d14628895d0ca6fb09ecf ]]
mkdir -p sources work tests/golden status
link_checked() {
    local path=$1 name=$2 expected=$3
    if [[ ! -L sources/$name ]]; then ln -s "$path" "sources/$name"; fi
    [[ $(readlink -f "sources/$name") == "$path" ]]
    [[ $(hash "sources/$name") == "$expected" ]]
    printf '%s  sources/%s\n' "$expected" "$name"
}
{
    link_checked "$repo/tests/fixtures/population-a.txt" population-a.txt 58806ad5ab42d7ac2de15630649b919736a09561bec8badfa08ebd403a79f87f
    link_checked "$repo/tests/fixtures/population-b.txt" population-b.txt d42c7dfe4931066e816db9f78ffebfcfd650b5f88b6e326f520e8d20b051b757
    link_checked "$data/subset.vcf.gz" subset.vcf.gz 54195d702f34d25d26dca06c7857de6646dbcefb8c0a82c3a82e28ceae1b5dff
    link_checked "$data/subset.bcf" subset.bcf 21088a00f48233d3d302948d59a103fa53e8902c1c43ad0df60170bfc40e2f50
} > "inputs.$$.sha256"
mv "inputs.$$.sha256" inputs.sha256
vcf=(--gzvcf sources/subset.vcf.gz)
bcf=(--bcf sources/subset.bcf)
filters=(--min-alleles 2 --max-alleles 2 --remove-indels --minQ 40 --minGQ 20 --minDP 5 --maxDP 30 --min-meanDP 10 --max-missing 0.9 --maf 0.1 --recode)
fst=(--weir-fst-pop sources/population-a.txt --weir-fst-pop sources/population-b.txt)
pcargs=(--keep sources/population-a.txt --max-missing 1 --thin 100000)
run_one() {
    local core=$1 base=$2 suffix=$3
    shift 3
    local binary=$original
    if [[ $base == v010-pca* ]]; then
        [[ -n $pca && $("$pca" --version 2>&1) == 'VCFtools (0.1.17)' ]] || return 0
        binary=$pca
    fi
    local dest=tests/golden/$base.$suffix
    local expected
    expected=$(awk -v path="$dest" '$2==path {print $1}' "$golden")
    [[ ${#expected} == 64 ]]
    if [[ -f "$dest" ]]; then
        [[ $(hash "$dest") == "$expected" ]]
        return 0
    fi
    local scratch result exit_code=0 actual=- bytes=0 state=FAILED
    scratch=$(mktemp -d "work/$base.XXXXXXXX")
    result=$scratch/$base.$suffix
    printf '%s\n' "$BASHPID" > "$scratch/runner.pid"
    printf '%s CPU %s START\n' "$base" "$core"
    taskset -c "$core" "$binary" "$@" --out "$scratch/$base" > "$scratch/stdout" 2>"$scratch/stderr" || exit_code=$?
    if [[ -f $result ]]; then
        actual=$(taskset -c "$core" sha256sum "$result" | cut -d' ' -f1)
        bytes=$(stat -c %s "$result")
        if [[ $exit_code == 0 && "$actual" == "$expected" ]]; then
            ln "$result" "$dest"
            state=OK
        elif [[ $exit_code == 0 ]]; then
            state=MISMATCH
        fi
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$dest" "$state" "$exit_code" "$bytes" "$expected" "$actual" "$(hash "$binary")" > "$scratch/status.tsv"
    cp "$scratch/status.tsv" "status/$base.tsv"
    printf '%s %s exit=%s bytes=%s\n' "$base" "$state" "$exit_code" "$bytes"
}
if [[ ${PCA_ONLY:-0} != 1 ]]; then
    run_one 168 v010-diff-site-discordance diff.sites "${vcf[@]}" --gzdiff sources/subset.vcf.gz --diff-site-discordance &
    run_one 169 subset-filtered-bcf-recode recode.vcf "${bcf[@]}" "${filters[@]}" &
    run_one 170 subset-filtered-bcf-recode-info-all recode.vcf "${bcf[@]}" "${filters[@]}" --recode-INFO-all &
    run_one 171 v010-hardy hwe "${vcf[@]}" --hardy &
    run_one 172 v010-het het "${vcf[@]}" --het &
    run_one 173 v010-depth idepth "${vcf[@]}" --depth &
    run_one 174 v010-missing-indv imiss "${vcf[@]}" --missing-indv &
    run_one 175 v010-site-pi sites.pi "${vcf[@]}" --site-pi &
    run_one 176 v010-window-pi windowed.pi "${vcf[@]}" --window-pi 100000 --window-pi-step 50000 &
    run_one 177 v010-site-fst weir.fst "${vcf[@]}" "${fst[@]}" &
    run_one 178 v010-window-fst windowed.weir.fst "${vcf[@]}" "${fst[@]}" --fst-window-size 100000 --fst-window-step 50000 &
    run_one 179 v010-tajima Tajima.D "${vcf[@]}" --TajimaD 100000 &
    (run_one 180 v010-site-quality lqual "${vcf[@]}" --site-quality
     run_one 180 v010-geno-r2 geno.ld "${vcf[@]}" --thin 50000 --geno-r2 --ld-window 20 --ld-window-bp 500000 --min-r2 0.01) &
    (run_one 181 v010-chr1-1m recode.bcf "${bcf[@]}" --chr chr1 --to-bp 1000000 --recode-bcf --recode-INFO-all
     run_one 181 subset-freq2 frq "${vcf[@]}" --freq2) &
    wait
fi
if [[ -n "$pca" ]]; then
    run_one "${PCA_NORM_CPU:-180}" v010-pca pca "${vcf[@]}" "${pcargs[@]}" --pca &
    run_one "${PCA_RAW_CPU:-181}" v010-pca-no-norm pca "${vcf[@]}" "${pcargs[@]}" --pca-no-norm &
    wait
fi
{
    printf 'path\tstatus\texit_code\tbytes\texpected_sha256\tactual_sha256\toriginal_binary_sha256\n'
    cat status/*.tsv | sort
} > recovery.tsv
sha256sum --check --strict inputs.sha256
if [[ -n "$pca" && ${PCA_ONLY:-0} != 1 ]]; then
    here=$(dirname "$(realpath "$0")")
    "$here/toolchain.sh" "$original" > toolchain.tsv
    python3 "$here/verify.py" "$repo" > verified.tsv
fi
