#!/usr/bin/env bash
# Download, build and install SUNDIALS (IDA only) as static libraries, for the benchmark.
#
# Result: <repo>/build/sundials/install (headers in include/, static libraries in lib/ or lib64/).
# Idempotent: skips the download when the tarball is there, and the build when the IDA
# library is already installed. Remove build/sundials to start over.
set -euo pipefail

SUNDIALS_VERSION="7.9.0"   # newest 7.x release (https://github.com/LLNL/sundials/releases)

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "${script_dir}/../.." && pwd)"
base_dir="${repo_root}/build/sundials"
src_dir="${base_dir}/src"
build_dir="${base_dir}/build"
install_dir="${base_dir}/install"
tarball="${base_dir}/sundials-${SUNDIALS_VERSION}.tar.gz"
url="https://github.com/LLNL/sundials/releases/download/v${SUNDIALS_VERSION}/sundials-${SUNDIALS_VERSION}.tar.gz"

mkdir -p "${base_dir}"

# Download
if [[ ! -s "${tarball}" ]]; then
  echo "Downloading ${url}"
  curl -fL --retry 3 -o "${tarball}.part" "${url}"
  mv "${tarball}.part" "${tarball}"
fi

# Extract
if [[ ! -f "${src_dir}/CMakeLists.txt" ]]; then
  echo "Extracting into ${src_dir}"
  rm -rf "${src_dir}" "${src_dir}.tmp"
  mkdir -p "${src_dir}.tmp"
  tar -xzf "${tarball}" -C "${src_dir}.tmp" --strip-components=1
  mv "${src_dir}.tmp" "${src_dir}"
fi

# Already installed?
if compgen -G "${install_dir}/lib*/libsundials_ida.a" > /dev/null; then
  echo "SUNDIALS ${SUNDIALS_VERSION} already installed in ${install_dir}"
  exit 0
fi

# Configure, build, install
cmake -S "${src_dir}" -B "${build_dir}" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_INSTALL_PREFIX="${install_dir}" \
  -DSUNDIALS_PRECISION=double \
  -DSUNDIALS_INDEX_SIZE=32 \
  -DBUILD_SHARED_LIBS=OFF \
  -DBUILD_STATIC_LIBS=ON \
  -DBUILD_ARKODE=OFF \
  -DBUILD_CVODE=OFF \
  -DBUILD_CVODES=OFF \
  -DBUILD_IDA=ON \
  -DBUILD_IDAS=OFF \
  -DBUILD_KINSOL=OFF \
  -DENABLE_MPI=OFF \
  -DENABLE_OPENMP=OFF \
  -DENABLE_LAPACK=OFF \
  -DENABLE_KLU=OFF \
  -DEXAMPLES_ENABLE_C=OFF \
  -DEXAMPLES_INSTALL=OFF \
  -DBUILD_FORTRAN_MODULE_INTERFACE=OFF \
  -DENABLE_FORTRAN=OFF \
  -DBUILD_TESTING=OFF

cmake --build "${build_dir}" --parallel
cmake --install "${build_dir}"
echo "SUNDIALS ${SUNDIALS_VERSION} installed in ${install_dir}"
