#!/usr/bin/env bash
# Build the LXD image that every GPU CI job on muraka starts from: Ubuntu
# 24.04 with the host compilers NVHPC needs, cmake, and a CUDA-enabled ADIOS2
# built with nvfortran. NVHPC itself is not in the image: the x3d2-ci profile
# mounts the host's /opt/nvidia/hpc_sdk read-only, which keeps the image
# small, so ADIOS2 here is built against that same NVHPC.
#
# Needs the x3d2-ci profile (setup.sh creates it). Run as root or as a member
# of the lxd group. Rerunning builds a new image and moves the alias to it;
# jobs already running keep the old one, which is deleted afterwards.
#
#   NVHPC_VERSION   host NVHPC release under /opt/nvidia/hpc_sdk (25.3)
#   ADIOS2_VERSION  ADIOS2 git tag, matching cmake/ThirdPartyADIOS2.cmake (v2.12.1)
#   CUDA_VERSION    CUDA under that NVHPC that ADIOS2 is built with (12.8)
#   CUDA_ARCH       GPU architecture ADIOS2 is built for, 86 for the A4000 (86)
#   ALIAS           image alias the executor launches (x3d2-ci)
set -euo pipefail

LXC=/snap/bin/lxc
NVHPC_VERSION="${NVHPC_VERSION:-25.3}"
ADIOS2_VERSION="${ADIOS2_VERSION:-v2.12.1}"
CUDA_VERSION="${CUDA_VERSION:-12.8}"
CUDA_ARCH="${CUDA_ARCH:-86}"
ALIAS="${ALIAS:-x3d2-ci}"
PROFILE=x3d2-ci

nv="/opt/nvidia/hpc_sdk/Linux_x86_64/${NVHPC_VERSION}"
[ -x "$nv/compilers/bin/nvfortran" ] || { echo "No NVHPC at $nv on the host" >&2; exit 1; }
"$LXC" profile show "$PROFILE" >/dev/null 2>&1 || { echo "Profile $PROFILE is missing: run setup.sh" >&2; exit 1; }

build="x3d2-ci-build-$(date +%Y%m%d%H%M%S)"
trap '"$LXC" delete -f "$build" >/dev/null 2>&1 || true' EXIT

echo "==> Launching $build"
"$LXC" launch ubuntu:24.04 "$build" -p default -p "$PROFILE"
for i in $(seq 1 60); do
  "$LXC" exec "$build" -- getent hosts github.com >/dev/null 2>&1 && break
  [ "$i" -eq 60 ] && { echo "$build has no network" >&2; exit 1; }
  sleep 1
done

echo "==> Building ADIOS2 ${ADIOS2_VERSION} with NVHPC ${NVHPC_VERSION}"
"$LXC" exec "$build" \
  --env NV="$nv" \
  --env ADIOS2_VERSION="$ADIOS2_VERSION" \
  --env CUDA_VERSION="$CUDA_VERSION" \
  --env CUDA_ARCH="$CUDA_ARCH" \
  -- bash -euo pipefail <<'EOF'
export DEBIAN_FRONTEND=noninteractive
echo 'Acquire::Retries "5";' > /etc/apt/apt.conf.d/80-retries
apt-get update
# What the nvhpc package depends on, plus the build tools x3d2 uses.
apt-get install -y --no-install-recommends \
  ca-certificates git make cmake gcc g++ gfortran \
  libnuma1 libatomic1 libncursesw6 libtinfo6 openssh-client

# The executor runs each job in a login shell, which reads this.
cat > /etc/profile.d/x3d2-ci.sh <<PROFILE
export NVHPC_ROOT=$NV
export PATH=$NV/comm_libs/mpi/bin:$NV/compilers/bin:\$PATH
export LD_LIBRARY_PATH=$NV/comm_libs/mpi/lib:$NV/compilers/lib:/opt/adios2/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}
export CMAKE_PREFIX_PATH=/opt/adios2\${CMAKE_PREFIX_PATH:+:\$CMAKE_PREFIX_PATH}
# Jobs run as root inside the unprivileged container.
export OMPI_ALLOW_RUN_AS_ROOT=1
export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
PROFILE
. /etc/profile.d/x3d2-ci.sh

# The versioned nvcc: CMake finds the CUDA libraries relative to it, and the
# unversioned cuda/bin has no targets/ next to it, so linking fails there.
# Same options x3d2 uses when it builds ADIOS2 itself
# (cmake/ThirdPartyADIOS2.cmake), with CUDA on as for the NVHPC GPU backends.
git clone --depth 1 --branch "$ADIOS2_VERSION" https://github.com/ornladios/ADIOS2.git /tmp/adios2
cmake -S /tmp/adios2 -B /tmp/adios2-build \
  -DCMAKE_INSTALL_PREFIX=/opt/adios2 \
  -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=gcc \
  -DCMAKE_CXX_COMPILER=g++ \
  -DCMAKE_Fortran_COMPILER=nvfortran \
  -DCMAKE_CUDA_COMPILER="$NV/cuda/$CUDA_VERSION/bin/nvcc" \
  -DCMAKE_CUDA_ARCHITECTURES="$CUDA_ARCH" \
  -DBUILD_SHARED_LIBS=ON \
  -DBUILD_TESTING=OFF \
  -DADIOS2_BUILD_EXAMPLES=OFF \
  -DADIOS2_USE_Fortran=ON \
  -DADIOS2_USE_MPI=ON \
  -DADIOS2_USE_CUDA=ON \
  -DADIOS2_USE_HDF5=OFF \
  -DADIOS2_USE_CURL=OFF \
  -DADIOS2_USE_Python=OFF
cmake --build /tmp/adios2-build -j"$(nproc)"
cmake --install /tmp/adios2-build
rm -rf /tmp/adios2 /tmp/adios2-build

apt-get clean
rm -rf /var/lib/apt/lists/*
EOF

echo "==> Publishing $build as $ALIAS"
old=$("$LXC" image info "$ALIAS" 2>/dev/null | awk '/^Fingerprint:/ {print $2}' || true)
"$LXC" stop "$build"
"$LXC" publish "$build" --alias "$ALIAS" --reuse \
  description="x3d2 CI: Ubuntu 24.04, ADIOS2 ${ADIOS2_VERSION} (CUDA ${CUDA_ARCH}) for host NVHPC ${NVHPC_VERSION}"
if [ -n "$old" ]; then
  "$LXC" image delete "$old" || true
fi
echo "==> Done: $("$LXC" image info "$ALIAS" | awk '/^Fingerprint:/ {print $2}')"
