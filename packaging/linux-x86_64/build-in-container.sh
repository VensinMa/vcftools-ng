#!/usr/bin/env bash
set -euo pipefail

version=$(tr -d '[:space:]' </source/VERSION)
readonly version
readonly htslib_version=1.24
readonly bcftools_version=1.24
readonly libdeflate_version=1.25
readonly lapack_version=3.12.0
readonly lapack_sha256=eac9570f8e0ad6f30ce4b963f4f033f0f643e7c3912fc9ee6cd99120675ad48b
readonly htslib_sha256=28a8de191381c7a97a35675ceac76fa1ea95e7b678d6a2e9d600a7874e4077de
readonly bcftools_sha256=8caddc22610ee2851666047c859bb91da0c1e32d0c2ec553db6f153ad130e46f
readonly libdeflate_sha256=d11473c1ad4c57d874695e8026865e38b47116bbcb872bfc622ec8f37a86017d
readonly archive_name="vcftools-ng-v${version}-linux-x86_64"
readonly work_directory=/tmp/vcftools-ng-portable
readonly dependency_prefix="${work_directory}/prefix"
readonly package_root="${work_directory}/${archive_name}"

rm -rf "${work_directory}"
mkdir -p "${work_directory}/downloads" "${dependency_prefix}" \
    "${package_root}/bin" "${package_root}/lib" \
    "${package_root}/libexec" "${package_root}/LICENSES"

# A pre-provisioned manylinux build image can run with networking disabled.
if [[ ! -x /opt/rh/devtoolset-11/root/usr/bin/g++ ]] ||
    ! rpm -q zlib-devel >/dev/null; then
    yum install -y devtoolset-11-gcc-c++ zlib-devel >/dev/null
fi

# shellcheck source=/dev/null
source /opt/rh/devtoolset-11/enable
export CC=gcc
export CXX=g++
if ! command -v gfortran >/dev/null; then
    yum install -y devtoolset-11-gcc-gfortran >/dev/null
fi

if [[ -d /source-archives ]]; then
    for name in htslib.tar.bz2 bcftools.tar.bz2 libdeflate.tar.gz lapack.tar.gz; do
        cp "/source-archives/$name" "${work_directory}/downloads/$name"
    done
else
    curl -fsSL \
        "https://github.com/samtools/htslib/releases/download/${htslib_version}/htslib-${htslib_version}.tar.bz2" \
        -o "${work_directory}/downloads/htslib.tar.bz2"
    curl -fsSL \
        "https://github.com/samtools/bcftools/releases/download/${bcftools_version}/bcftools-${bcftools_version}.tar.bz2" \
        -o "${work_directory}/downloads/bcftools.tar.bz2"
    curl -fsSL \
        "https://github.com/ebiggers/libdeflate/archive/refs/tags/v${libdeflate_version}.tar.gz" \
        -o "${work_directory}/downloads/libdeflate.tar.gz"
    curl -fsSL \
        "https://archive.ubuntu.com/ubuntu/pool/main/l/lapack/lapack_${lapack_version}.orig.tar.gz" \
        -o "${work_directory}/downloads/lapack.tar.gz"
fi

echo "${htslib_sha256}  ${work_directory}/downloads/htslib.tar.bz2" \
    | sha256sum --check --status
echo "${bcftools_sha256}  ${work_directory}/downloads/bcftools.tar.bz2" \
    | sha256sum --check --status
echo "${libdeflate_sha256}  ${work_directory}/downloads/libdeflate.tar.gz" \
    | sha256sum --check --status

echo "${lapack_sha256}  ${work_directory}/downloads/lapack.tar.gz" \
    | sha256sum --check --status

tar -xzf "${work_directory}/downloads/lapack.tar.gz" -C "${work_directory}"
tar -xjf "${work_directory}/downloads/htslib.tar.bz2" -C "${work_directory}"
tar -xjf "${work_directory}/downloads/bcftools.tar.bz2" -C "${work_directory}"
tar -xzf "${work_directory}/downloads/libdeflate.tar.gz" -C "${work_directory}"

cmake \
    -S "${work_directory}/libdeflate-${libdeflate_version}" \
    -B "${work_directory}/libdeflate-build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX="${dependency_prefix}" \
    -DCMAKE_INSTALL_LIBDIR=lib \
    -DLIBDEFLATE_BUILD_STATIC_LIB=OFF \
    -DLIBDEFLATE_BUILD_GZIP=OFF \
    -DLIBDEFLATE_BUILD_TESTS=OFF \
    >/dev/null
cmake --build "${work_directory}/libdeflate-build" \
    --parallel "$(nproc)" >/dev/null
cmake --install "${work_directory}/libdeflate-build" >/dev/null

pushd "${work_directory}/htslib-${htslib_version}" >/dev/null
CPPFLAGS="-I${dependency_prefix}/include" \
LDFLAGS="-L${dependency_prefix}/lib" \
./configure \
    --prefix="${dependency_prefix}" \
    --disable-bz2 \
    --disable-lzma \
    --with-libdeflate \
    >/dev/null
make -j"$(nproc)" >/dev/null
make install >/dev/null
popd >/dev/null

pushd "${work_directory}/bcftools-${bcftools_version}" >/dev/null
# Keep the private helper relocatable even when it is invoked directly by a
# package diagnostic instead of through bin/vcftools-ng. The doubled dollar is
# consumed by make and the backslash preserves the remaining dollar for the
# linker, producing a literal $ORIGIN/../lib runtime search path. Use
# DT_RPATH for both private executables so the path is inherited by
# dependencies of libhts and liblapack in a minimal runtime image.
# shellcheck disable=SC2016
CPPFLAGS="-I${dependency_prefix}/include" \
PKG_CONFIG_PATH="${dependency_prefix}/lib/pkgconfig" \
LDFLAGS="-L${dependency_prefix}/lib -Wl,-rpath-link,${dependency_prefix}/lib "'-Wl,--disable-new-dtags,-rpath,\$$ORIGIN/../lib' \
./configure \
    --prefix="${dependency_prefix}" \
    --with-htslib="${dependency_prefix}" \
    --disable-bcftools-plugins \
    >/dev/null
make -j"$(nproc)" >/dev/null
make install >/dev/null
popd >/dev/null

# CMake probes complex routines even though PCA uses double precision.
# Rebuild the reference BLAS/LAPACK pair used for
# the locked PCA outputs. A host library can change eigenvector signs
# and near-null eigenspaces even with the same covariance matrix.
cmake \
    -S "${work_directory}/lapack-${lapack_version}" \
    -B "${work_directory}/lapack-build" \
    -DBUILD_SHARED_LIBS=ON -DBUILD_TESTING=OFF \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_POLICY_VERSION_MINIMUM=3.6 \
    "-DCMAKE_Fortran_FLAGS_RELEASE=-O2 -ffp-contract=off" \
    -DCMAKE_INSTALL_PREFIX="${dependency_prefix}" -DCMAKE_INSTALL_LIBDIR=lib \
    -DCMAKE_SKIP_INSTALL_RPATH=ON >/dev/null
cmake --build "${work_directory}/lapack-build" --parallel "$(nproc)" >/dev/null
cmake --install "${work_directory}/lapack-build" >/dev/null

cmake \
    -S /source \
    -B "${work_directory}/build" \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_TESTING=OFF \
    -DCMAKE_EXE_LINKER_FLAGS=-Wl,--disable-new-dtags \
    -DVCFTOOLS_NG_DEFER_LAPACK=OFF \
    -DBLA_VENDOR=Generic -DCMAKE_PREFIX_PATH="${dependency_prefix}" \
    -DCMAKE_INSTALL_PREFIX="${package_root}" \
    -DCMAKE_INSTALL_BINDIR=libexec \
    "-DCMAKE_INSTALL_RPATH=\$ORIGIN/../lib" \
    -DHTSLIB_ROOT="${dependency_prefix}" \
    >/dev/null
cmake --build "${work_directory}/build" --parallel "$(nproc)" >/dev/null
cmake --install "${work_directory}/build" >/dev/null
mv "${package_root}/libexec/vcftools-ng" \
   "${package_root}/libexec/vcftools-ng.bin"
cp "${dependency_prefix}/bin/bcftools" \
    "${package_root}/libexec/bcftools.bin"
cp /source/packaging/linux-x86_64/launcher.sh \
    "${package_root}/bin/vcftools-ng"
# Source READMEs can refer to the last published release while a new
# archive is being qualified. Ship versioned portable instructions instead.
for lang in "" ".zh-CN"; do
    guide="README${lang}.md"
    sed "s/@VERSION@/${version}/g" \
        "/source/packaging/linux-x86_64/README.portable${lang}.md" \
        >"${package_root}/${guide}"
    cp "${package_root}/${guide}" "${package_root}/share/doc/vcftools_ng/${guide}"
done
cp /source/LICENSE "${package_root}/LICENSES/vcftools-ng-LICENSE"
cp /source/NOTICE "${package_root}/NOTICE"
cp "${work_directory}/htslib-${htslib_version}/LICENSE" \
    "${package_root}/LICENSES/HTSlib-LICENSE"
cp "${work_directory}/bcftools-${bcftools_version}/LICENSE" \
    "${package_root}/LICENSES/BCFtools-LICENSE"
cp "${work_directory}/lapack-${lapack_version}/LICENSE" \
    "${package_root}/LICENSES/LAPACK-LICENSE"
cp "${work_directory}/libdeflate-${libdeflate_version}/COPYING" \
    "${package_root}/LICENSES/libdeflate-LICENSE"

chmod 0755 "${package_root}/bin/vcftools-ng" \
    "${package_root}/libexec/bcftools.bin" \
    "${package_root}/libexec/vcftools-ng.bin"

export LD_LIBRARY_PATH="${dependency_prefix}/lib:${dependency_prefix}/lib64"

declare -a dependency_queue=(
    "${package_root}/libexec/vcftools-ng.bin"
    "${package_root}/libexec/bcftools.bin"
)
declare -a dependency_sources=()
queue_index=0

while ((queue_index < ${#dependency_queue[@]})); do
    dependency_file=${dependency_queue[queue_index]}
    queue_index=$((queue_index + 1))

    while IFS='|' read -r soname source_path; do
        case "${soname}" in
            libc.so.*|libm.so.*|libpthread.so.*|libdl.so.*|librt.so.*|\
            libresolv.so.*|libutil.so.*|ld-linux-x86-64.so.*)
                continue
                ;;
        esac

        target_path="${package_root}/lib/${soname}"
        if [[ ! -e "${target_path}" ]]; then
            cp -L "${source_path}" "${target_path}"
            chmod 0755 "${target_path}"
            dependency_queue+=("${target_path}")
            dependency_sources+=("${source_path}")
        fi
    done < <(
        ldd "${dependency_file}" \
            | awk '$2 == "=>" && $3 ~ /^\// { print $1 "|" $3 }'
    )
done

for library in libblas.so.3 liblapack.so.3; do
    cmp "${dependency_prefix}/lib/$library" "${package_root}/lib/$library"
done
# Do not let the build environment hide a missing transitive dependency.
unset LD_LIBRARY_PATH

for executable in \
    "${package_root}/libexec/vcftools-ng.bin" \
    "${package_root}/libexec/bcftools.bin"; do
    if ldd "${executable}" | grep -q "not found"; then
        ldd "${executable}" >&2
        echo "error: unresolved runtime dependency in ${executable}" >&2
        exit 1
    fi
done

for source_path in "${dependency_sources[@]}"; do
    if ! rpm -qf "${source_path}" >/dev/null 2>&1; then
        continue
    fi
    rpm_package=$(
        rpm -qf --queryformat '%{NAME}' "${source_path}" 2>/dev/null
    )
    license_target="${package_root}/LICENSES/system-${rpm_package}"
    mkdir -p "${license_target}"
    while IFS= read -r license_path; do
        [[ -f "${license_path}" ]] || continue
        cp -L "${license_path}" \
            "${license_target}/$(basename "${license_path}")"
    done < <(rpm -qL "${rpm_package}" | grep '^/usr/share/licenses/' || true)
    rmdir "${license_target}" 2>/dev/null || true
done

# A source checkout may have a private umask. Everyone must be able
# to read the notices, licenses and documentation in a shared install.
chmod -R a+rX,go-w "${package_root}"

strip --strip-unneeded \
    "${package_root}/libexec/vcftools-ng.bin" \
    "${package_root}/libexec/bcftools.bin"
find "${package_root}/lib" -type f -exec strip --strip-unneeded {} + \
    2>/dev/null || true

"${package_root}/bin/vcftools-ng" --version
"${package_root}/libexec/bcftools.bin" --version | head -n 2

rm -f "/output/${archive_name}.tar.gz" \
    "/output/${archive_name}.tar.gz.sha256"
pushd "${work_directory}" >/dev/null
find "${archive_name}" -print0 \
    | LC_ALL=C sort -z \
    | tar \
        --null \
        --no-recursion \
        --files-from=- \
        --mtime='UTC 2026-07-25' \
        --owner=0 \
        --group=0 \
        --numeric-owner \
        -czf "/output/${archive_name}.tar.gz"
popd >/dev/null
pushd /output >/dev/null
sha256sum "${archive_name}.tar.gz" \
    >"${archive_name}.tar.gz.sha256"
popd >/dev/null

chown "${HOST_UID}:${HOST_GID}" \
    "/output/${archive_name}.tar.gz" \
    "/output/${archive_name}.tar.gz.sha256"
