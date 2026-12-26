#!/usr/bin/env bash
# Emit content identifiers and runtime library versions, without local paths.
set -euo pipefail
export LC_ALL=C
printf 'build\tcomponent\tsha256\n'
identify() {
    printf '%s\t%s\t%s\n' "$1" "$(basename "$(realpath "$2")")" "$(sha256sum "$2" | cut -d' ' -f1)"
}
identify source pca-build/vcftools-v0.1.17.tar.gz
for build in locked pca; do
    if [[ $build == locked ]]; then
        binary=${1:?VCFtools 0.1.17 binary}
    else
        binary=pca-build/vcftools-pca
    fi
    identify "$build" "$binary"
    while read -r lib; do
        identify "$build" "$lib"
    done < <(ldd "$binary" | awk '$2=="=>" && $3~/^\// {print $3}' | sort)
done
