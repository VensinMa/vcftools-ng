#!/usr/bin/env bash
# Fetch the Ubuntu 24.04 reference numerical libraries privately. No installation.
set -euo pipefail
umask 077
mkdir -p pca-build/noble
cd pca-build/noble
export LC_ALL=C GNUPGHOME=$PWD TMPDIR=$PWD
fetch() {
    local base
    if [[ -f $2 ]]; then return; fi
    for base in https://archive.ubuntu.com/ubuntu https://mirrors.tuna.tsinghua.edu.cn/ubuntu https://mirrors.aliyun.com/ubuntu https://mirrors.ustc.edu.cn/ubuntu; do
        if curl --fail --silent --show-error --location --connect-timeout 5 --max-time 25 "$base/$1" -o "$2.part"; then
            mv "$2.part" "$2"
            return
        fi
    done
    return 1
}
fetch dists/noble/InRelease InRelease
gpgv --keyring /usr/share/keyrings/ubuntu-archive-keyring.gpg InRelease
fetch dists/noble/main/binary-amd64/Packages.xz Packages.xz
awk 'length($1)==64 && $3=="main/binary-amd64/Packages.xz" {print $1 "  Packages.xz"}' InRelease | sha256sum -c -
xzcat Packages.xz | awk '
    /^Package: / {pkg=$2; wanted=(pkg=="libblas3" || pkg=="liblapack3")}
    wanted && /^Filename: / {file=$2}
    wanted && /^SHA256: / {print pkg, file, $2}
' > packages.txt
test "$(wc -l < packages.txt)" -eq 2
while read -r name file digest; do
    fetch "$file" "$name.deb"
    printf '%s  %s.deb\n' "$digest" "$name" | sha256sum --strict -c -
    dpkg-deb -x "$name.deb" unpack
done < packages.txt
mkdir -p lib
for name in blas lapack; do
    ln -s "../unpack/usr/lib/x86_64-linux-gnu/$name/lib$name.so.3" lib/
done
