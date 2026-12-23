Advanced Build Configuration
============================

This page covers the individual build options in detail. See
:doc:`../getting_started` for the overall CMake workflow and a summary table of
every option.

Selecting a Backend
-------------------

``ENABLE_BACKEND`` chooses which GPU backend is compiled alongside the CPU
(host OpenMP) backend, which is always built:

.. code-block:: bash

   -DENABLE_BACKEND=OFF       # CPU only (default)
   -DENABLE_BACKEND=CUDA      # CUDA Fortran, NVHPC/PGI only
   -DENABLE_BACKEND=OMP_TGT   # OpenMP target offload

Both GPU backends additionally require the target architecture in
``BACKEND_ARCH`` (see the per-backend sections below); only the default ``OFF``
builds without it.

The setting decides which allocator and backend sources are compiled, which
compiler and linker flags are applied, and which tests are registered. Building
more than one GPU backend at a time is not supported.

CUDA Backend
~~~~~~~~~~~~

Requires NVHPC or PGI; configuring fails with any other compiler. The compute
capability is required and comes from ``BACKEND_ARCH``, given in nvfortran's
``ccXX`` form (``cc80`` for an A100); configuring fails if it is unset or has
any other form. The build adds ``-cuda -gpu=<arch>`` when compiling and linking,
and links the Poisson solver against ``cuFFTMp``
(``-cudalib=cufftmp``) in an MPI build or against plain ``cuFFT``
(``-cudalib=cufft``) without one. cuFFTMp distributes a single transform across
ranks and its nvfortran wrapper calls ``MPI_Comm_f2c``, so it cannot be linked
into a serial build; a serial build is one rank, which plain cuFFT handles on
its own.

OpenMP Target Offload Backend
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Requires a compiler implementing OpenMP 5.0 or newer (gfortran reports
4.5 but implements the constructs used, and is accepted). Cray, GNU, Flang and Intel
ifx are supported; classic ifort cannot offload and is rejected at configure
time. NVHPC/PGI is rejected too: NVIDIA GPUs are targeted with LLVM Flang
instead, and nvfortran remains the compiler of the CUDA backend. Each enables offload differently, and the build
detects the compiler and applies what it needs, so no manual offload flags are
required with any of them.

.. list-table::
   :header-rows: 1
   :widths: 16 44 40

   * - Compiler
     - Flags applied by the build
     - ``BACKEND_ARCH``
   * - Cray
     - ``-eF`` when compiling and ``-h omp`` when linking.
     - Must be set, but is not passed on: the offload target is selected by the
       Cray programming environment rather than by CMake.
   * - GNU
     - ``-fopenmp`` and ``--offload-arch=<arch>``.
     - ``gfx<model>``. Configuring fails on any other form.
   * - Flang
     - ``-fopenmp --offload-arch=<arch>``, plus ``-fopenmp-version=51`` (see
       `Building with Flang`_ below).
     - ``gfx<model>`` for AMD, or ``ccXX`` / ``sm_XX`` for NVIDIA (``cc80``
       is passed on as ``sm_80``). Configuring fails on any other form.
       NVIDIA needs Flang 23 or newer, built with the NVPTX target and the
       CUDA offload runtime, and a CUDA toolkit the driver can find (e.g.
       ``ptxas`` on ``PATH``; without it the build fails with a PTX 4.2
       error). See `Building LLVM Flang for GPU offloading`_.
   * - Intel ifx
     - ``-fopenmp-targets=spir64`` for ``BACKEND_ARCH=spir64``, otherwise
       ``-fopenmp-targets=spir64_gen -Xopenmp-target-backend "-device <arch>"``,
       on top of the ``-fiopenmp`` that ``FindOpenMP`` supplies.
     - ``spir64`` builds SPIR-V that the driver compiles at first launch and
       runs on any Intel GPU. Any other value is an ``ocloc`` device name
       compiled ahead of time, e.g. ``pvc`` (Data Center GPU Max) or ``bmg``
       (Arc B-series); ``ocloc compile --help`` lists them.

``BACKEND_ARCH`` is required for every GPU build, whatever the compiler, and is
set at configure time:

.. code-block:: bash

   -DENABLE_BACKEND=OMP_TGT -DBACKEND_ARCH=gfx942

Vendor selection is automatic: the build defines ``OMP_TGT_NVIDIA`` for
Flang with an NVIDIA ``BACKEND_ARCH``, ``OMP_TGT_AMD`` for Flang with a
``gfx`` one and for Cray and GNU, and ``OMP_TGT_INTEL`` for ifx.
Note that the Cray path assumes an AMD target. Every supported compiler names
device arrays with the OpenMP 5.1 ``has_device_addr`` clause.

The pencil group width ``SZ``, set in ``src/backend/omptgt/common.f90``, is
matched to the width the GPU runs a wavefront (warp) at, so that one group
fills one wavefront:

.. list-table::
   :header-rows: 1
   :widths: 45 15 40

   * - Target
     - ``SZ``
     - ``BACKEND_ARCH``
   * - NVIDIA
     - 32
     - ``ccXX`` / ``sm_XX``
   * - AMD GCN and CDNA (MI100, MI200, MI300)
     - 64
     - ``gfx9xx``, e.g. ``gfx90a``, ``gfx942``
   * - AMD RDNA (Radeon)
     - 32
     - ``gfx10xx``, ``gfx11xx``, ``gfx12xx``, e.g. ``gfx1100``
   * - Intel
     - 16
     - any

RDNA runs wavefronts 32 wide, while GCN and CDNA run them 64 wide. From
``BACKEND_ARCH`` the build defines ``OMP_TGT_AMD_RDNA`` for an RDNA target
and ``OMP_TGT_AMD_CDNA`` for any other AMD one (including Cray, whose
``BACKEND_ARCH`` may not be a ``gfx`` name), and ``common.f90`` picks ``SZ``
from them. ``SZ`` affects performance only: no kernel relies on it matching
the hardware.

The double-precision build needs FP64 on the device, which Intel's integrated
and most Arc GPUs lack: kernels then fail to load with ``Double type is not
supported on this platform``. Build with ``SINGLE_PREC=ON`` on those. With
more than one rank, Intel MPI must be told to expect device buffers with
``I_MPI_OFFLOAD=1``; the tests set it.

Building with Flang
--------------------

x3d2 builds with both upstream LLVM Flang and AMD's ROCm ``amdflang``; CMake
reports either as a ``CMAKE_Fortran_COMPILER_ID`` of ``LLVMFlang`` or
``Flang``, and the build treats the two identically.

Minimum version
~~~~~~~~~~~~~~~

Compiling the OpenMP target offload backend (``ENABLE_BACKEND=OMP_TGT``)
requires **flang-22 or newer**. Earlier releases cannot compile the OpenMP
constructs used by the offload sources, even with the version flag described
below. Offloading to an NVIDIA GPU requires **flang-23 or newer**, and
configuring fails with an older one: flang-22 cannot compile math intrinsics
such as ``exp`` for NVIDIA, while flang-23 maps them onto CUDA's libdevice.
A CPU-only build (``ENABLE_BACKEND=OFF``) has no such requirement
beyond a Flang release recent enough to support ``-std=f2018``.

OpenMP version flag
~~~~~~~~~~~~~~~~~~~~

Flang defaults to parsing OpenMP 3.1, which rejects both ``declare target`` in
a pure procedure (added in OpenMP 4.5) and the ``loop`` construct (added in
OpenMP 5.0) that the sources use. The build always adds
``-fopenmp-version=51`` for Flang, for both the CPU and ``OMP_TGT`` backends,
so this does not need to be set manually.

Locating the OpenMP runtime (``libomp.so``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Flang links against ``libomp.so`` out of its own toolchain installation, which
is usually not on the loader's default search path. Neither the Flang driver
nor CMake's ``FindOpenMP`` (which reports only ``-fopenmp`` for Flang) leaves
a library path behind for CMake to turn into an RPATH, so binaries would link
successfully but fail to start with an error such as ``libomp.so: cannot open
shared object file``.

To avoid depending on ``LD_LIBRARY_PATH`` at runtime, the build locates
``libomp.so`` itself and adds its directory to the RPATH of every target that
links OpenMP. It first asks the compiler driver
(``flang -print-file-name=libomp.so``), then falls back to searching
``lib``/``lib64``/``lib/<triple>`` next to the compiler's install prefix,
which covers both a plain LLVM install and the ROCm layout.

If detection fails, configuring emits a warning and the resulting binaries
will only run with ``libomp.so``'s directory on ``LD_LIBRARY_PATH``. Point the
build at it directly instead:

.. code-block:: bash

   -DFLANG_OPENMP_RUNTIME_DIR=/path/to/directory/containing/libomp.so

Building LLVM Flang for GPU offloading
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A Flang that offloads needs more than the ``flang`` driver: the OpenMP runtime
for the host, the offload runtime with the plugin for the GPU vendor, and the
OpenMP device runtime built for the GPU itself. Packaged LLVM releases often
lack the GPU parts, so building LLVM from source is the reliable way to get
them. The commands below build LLVM 23.1.8 into a separate install prefix.
Change the paths to match where the source is unpacked.

Prerequisites:

- A recent C/C++ compiler (``clang`` or ``gcc``) and CMake.
- For NVIDIA, the CUDA toolkit, with its ``bin`` directory on ``PATH`` both
  while building LLVM and whenever Flang compiles x3d2. Flang finds CUDA
  through ``ptxas`` and uses CUDA's libdevice for math functions such as
  ``exp`` on the GPU.
- For AMD, ROCm. Its device libraries supply the GPU math functions, and its
  HSA runtime runs the kernels.
- Time, disk and memory: Flang and MLIR take hours to build, need tens of GB
  of disk, and need several GB of memory per link job.

**NVIDIA** (``BACKEND_ARCH=ccXX`` or ``sm_XX``):

.. code-block:: bash

   cmake -S $HOME/llvm-23.1.8/llvm -B $HOME/llvm-23.1.8/build-nvidia \
     -DCMAKE_BUILD_TYPE=Release \
     -DCMAKE_INSTALL_PREFIX=$HOME/llvm-23.1.8/install-nvidia \
     -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
     -DLLVM_ENABLE_PROJECTS="clang;lld;mlir;flang" \
     -DLLVM_ENABLE_RUNTIMES="compiler-rt;openmp;offload;flang-rt" \
     -DLLVM_TARGETS_TO_BUILD="host;NVPTX" \
     -DLLVM_RUNTIME_TARGETS="default;nvptx64-nvidia-cuda" \
     -DRUNTIMES_nvptx64-nvidia-cuda_LLVM_ENABLE_RUNTIMES="openmp;libc" \
     -DRUNTIMES_nvptx64-nvidia-cuda_LIBOMP_FORTRAN_MODULES=OFF

**AMD** (``BACKEND_ARCH=gfxXXX``):

.. code-block:: bash

   cmake -S $HOME/llvm-23.1.8/llvm -B $HOME/llvm-23.1.8/build-amd \
     -DCMAKE_BUILD_TYPE=Release \
     -DCMAKE_INSTALL_PREFIX=$HOME/llvm-23.1.8/install-amd \
     -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++ \
     -DLLVM_ENABLE_PROJECTS="clang;lld;mlir;flang" \
     -DLLVM_ENABLE_RUNTIMES="compiler-rt;openmp;offload;flang-rt" \
     -DLLVM_TARGETS_TO_BUILD="host;AMDGPU" \
     -DLLVM_RUNTIME_TARGETS="default;amdgcn-amd-amdhsa" \
     -DRUNTIMES_amdgcn-amd-amdhsa_LLVM_ENABLE_RUNTIMES="openmp" \
     -DRUNTIMES_amdgcn-amd-amdhsa_LIBOMP_FORTRAN_MODULES=OFF

To target both vendors from one install, list both architectures in
``LLVM_TARGETS_TO_BUILD`` and both triples in ``LLVM_RUNTIME_TARGETS``, and
give each triple its own pair of ``RUNTIMES_<triple>_...`` options.

Then build and install in one step, shown here for NVIDIA (use
``build-amd`` for AMD). Set ``-j`` to about the core count, and lower it if a
link runs out of memory:

.. code-block:: bash

   cmake --build $HOME/llvm-23.1.8/build-nvidia --target install -j 32

Notes on these options:

- ``CMAKE_BUILD_TYPE=Release`` matters: a Debug LLVM compiles x3d2 several
  times slower. Check the installed compiler with ``flang --version``. A
  ``Build config: +unoptimized, +assertions`` line means a Debug build. That
  line can also mean ``install`` was never run after a Release build, leaving
  an older compiler in the prefix.
- ``RUNTIMES_<triple>_LIBOMP_FORTRAN_MODULES=OFF`` stops the GPU runtimes
  build from compiling OpenMP's Fortran module (``omp_lib``) for the GPU.
  Without it, that build fails with ``Cannot parse module file for module
  'iso_c_binding'``, because Flang's intrinsic modules exist for the host
  only. x3d2 does not need a GPU copy: both halves of an offloading compile
  read the host ``omp_lib.mod``. Keep the ``RUNTIMES_<triple>_`` prefix.
  Without it the option also removes the host ``omp_lib.mod``, which both
  the CPU and the ``OMP_TGT`` backends need.
- The NVIDIA command also builds LLVM's C library for the GPU (``libc`` in
  ``RUNTIMES_nvptx64-nvidia-cuda_LLVM_ENABLE_RUNTIMES``), as the tested build
  did. Flang 23 may not need it, because it maps math functions onto CUDA's
  libdevice, but a build without it has not been tested. The AMD build works
  without it.

Before building x3d2, check that the new compiler offloads. Save this
program as ``t_omp.f90``:

.. code-block:: fortran

   program t
     use omp_lib
     real(8) :: x(100)
     integer :: n(100), i
     x = 1
     print *, "devices:", omp_get_num_devices()
     !$omp target teams distribute parallel do map(tofrom:x, n)
     do i = 1, 100
       x(i) = exp(-x(i)*i)
       n(i) = nint(i*0.6d0)
     end do
     print *, x(50), exp(-50d0), n(50)
   end program t

Compile and run it with the GPU's architecture, e.g. ``sm_90`` for an H100 or
``gfx942`` for an MI300X:

.. code-block:: bash

   $HOME/llvm-23.1.8/install-nvidia/bin/flang -fopenmp -fopenmp-version=51 \
     --offload-arch=sm_90 -O3 t_omp.f90 -o t_omp && ./t_omp

It should report at least one device, the same number twice, and ``30``.
An error saying that PTX version 4.2 does not support the target means
Flang did not find CUDA. Put the CUDA toolkit's ``bin`` directory on
``PATH`` and try again.

Finally, build x3d2 with this Flang. MPI's Fortran modules are specific to
the compiler that built them, so the MPI wrapper passed as
``CMAKE_Fortran_COMPILER`` must come from an MPI built with this Flang:

.. code-block:: bash

   export PATH=$HOME/llvm-23.1.8/install-nvidia/bin:$PATH
   cmake -S . -B build -DCMAKE_Fortran_COMPILER=mpif90 \
     -DENABLE_BACKEND=OMP_TGT -DBACKEND_ARCH=sm_90

Building without MPI
--------------------

MPI is enabled by default. Turning it off builds a serial executable that runs
as a single rank and needs no MPI installation or launcher:

.. code-block:: bash

   -DWITH_MPI=OFF

``CMAKE_Fortran_COMPILER`` is then the compiler itself rather than an MPI
wrapper. Do not pass ``mpif90`` or ``mpifort`` here: the wrapper puts the MPI
library back on the compile and link lines, which defeats the point of the
option. Name the compiler that matches the backend, for example ``nvfortran``
for ``ENABLE_BACKEND=CUDA``, ``ftn`` on a Cray machine, or ``gfortran`` for a
CPU build with GNU:

.. code-block:: bash

   cmake -S . -B build -DWITH_MPI=OFF \
     -DCMAKE_Fortran_COMPILER=nvfortran -DENABLE_BACKEND=CUDA -DBACKEND_ARCH=cc80

The code still calls MPI unconditionally; ``src/mpi.f90`` supplies serial
stand-ins for the MPI entities x3d2 uses, under which every collective is the
identity, the rank is 0 and the communicator size is 1. Add new stubs there
rather than guarding call sites.

Three things follow from the single rank:

* ``WITH_2DECOMPFFT`` is forced off, because 2decomp-fft is an MPI library. The
  FFT-based Poisson solver is therefore unavailable in a serial build.
* ``ENABLE_BACKEND=CUDA`` links plain ``cuFFT`` rather than ``cuFFTMp``, as
  described under `CUDA Backend`_ above. This is transparent: the CUDA Poisson
  solver already falls back to plain cuFFT at runtime wherever cuFFTMp is
  unavailable.
* Only the single-rank tests are registered, and they run the executable
  directly instead of through ``mpirun``.

``WITH_ADIOS2`` still works: ADIOS2 is built without MPI to match, and x3d2
uses its serial bindings. See :ref:`adios2-and-mpi` below.

Configuring 2decomp-fft Support
-------------------------------

The FFT-based Poisson solver is built against `2decomp-fft
<https://github.com/xcompact3d/2decomp-fft>`_ and is enabled by default. Disable
it if you do not need the FFT Poisson solver, which also avoids the download:

.. code-block:: bash

   -DWITH_2DECOMPFFT=OFF

By default the library is downloaded and built into the build tree, into a
directory keyed by version and precision (``decomp2d-opt-dp-<version>``, or
``-sp-`` for a ``SINGLE_PREC=ON`` build) so that a double and a single precision
build do not collide. To use a pre-built installation instead, point
``decomp2d_install_dir`` at its prefix:

.. code-block:: bash

   -Ddecomp2d_install_dir=/path/to/2decomp-fft/install

The library must match the precision x3d2 is built with.

Configuring ADIOS2 Support
--------------------------

x3d2 can leverage the ADIOS2 library for high-performance I/O operations used by the checkpoint and snapshot system. This section explains how to build x3d2 with ADIOS2 support.

Enabling ADIOS2 Support
~~~~~~~~~~~~~~~~~~~~~~~

To build x3d2 with ADIOS2 support, use the ``WITH_ADIOS2`` CMake option:

.. code-block:: bash

   -DWITH_ADIOS2=ON

ADIOS2 Installation Options
~~~~~~~~~~~~~~~~~~~~~~~~~~~

x3d2 provides two approaches for using ADIOS2:

1. **Built-in ADIOS2 (Default)**: By default, x3d2's build system automatically downloads and builds ADIOS2 for you.

2. **System ADIOS2**: Use an existing ADIOS2 installation on your system.

The built-in ADIOS2 is fetched and compiled *during the build*, not during
configuration, so ``cmake -S . -B build`` returns quickly and the first
``cmake --build build`` is what downloads and builds it. It is reused on
subsequent builds; to deliberately re-fetch the pinned tag, build the
``adios2-<version>-update`` target.

Using an Existing ADIOS2 Installation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default, x3d2 will not use an ADIOS2 installation already present on your system. If you want to use an existing ADIOS2 installation, you need to set ``-DUSE_SYSTEM_ADIOS2=ON``. Configuring fails if ``USE_SYSTEM_ADIOS2=ON`` but no installation is found.

If ADIOS2 is installed in a standard location, no additional configuration is needed:

.. code-block:: bash

   -DWITH_ADIOS2=ON -DUSE_SYSTEM_ADIOS2=ON

For custom installation locations, provide the path to CMake:

.. code-block:: bash

   -DWITH_ADIOS2=ON -DUSE_SYSTEM_ADIOS2=ON -DADIOS2_ROOT_DIR=/path/to/adios2/installation

Nothing is probed from the installation to tell whether it was built with CUDA,
so say so with ``-DADIOS2_WITH_CUDA=ON``. This registers the ADIOS2 tests on a
GPU build; it is ignored when ADIOS2 is built from source, where the build
decides for itself.

.. _adios2-and-mpi:

ADIOS2 and MPI
~~~~~~~~~~~~~~

ADIOS2 follows ``WITH_MPI``. The built-in ADIOS2 is configured with
``ADIOS2_USE_MPI`` to match, and the build links the Fortran bindings ADIOS2
exports for that configuration: ``adios2::fortran_mpi`` with MPI,
``adios2::fortran`` without it.

The two must agree, because ADIOS2's ``adios2_init`` and ``adios2_open`` take a
communicator only in an MPI build; without one they take no communicator at
all, which is a difference in the argument list rather than in a value that
could be passed through. x3d2 keeps the communicator flowing through its own
I/O layer regardless and drops it in the two wrappers at the top of
``src/io/adios2/io.f90``.

With ``USE_SYSTEM_ADIOS2=ON`` in an MPI build, the MPI component is required,
so configuring fails against a serial installation rather than failing to
compile later.

When to Build a Custom ADIOS2
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In some cases, you may need to build ADIOS2 specifically for use with x3d2. This is particularly important when:

- The system ADIOS2 was built with a different MPI implementation than what you're using for x3d2
- You don't have admin privileges to install ADIOS2 system-wide
- You need specific ADIOS2 features not available in your system's version

To use the built-in ADIOS2 (default behaviour):

.. code-block:: bash

   -DWITH_ADIOS2=ON

CUDA Architecture for the ADIOS2 Build
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The built-in ADIOS2 is compiled with CUDA support for the CUDA backend
(``ENABLE_BACKEND=CUDA``) only. ``OMP_TGT`` reaches ADIOS2 through the
host-staged path on every vendor, NVIDIA with Flang included, and gets the
plain CPU build.

It reuses ``BACKEND_ARCH``, stripped to the bare compute
capability that ``CMAKE_CUDA_ARCHITECTURES`` expects, so ``-DBACKEND_ARCH=cc80``
builds ADIOS2's CUDA sources for ``80``. There is no separate option to set, and
nothing is probed from the build machine, so a GPU-less login or build node
configures the same way as a compute node.

Library Path Configuration
~~~~~~~~~~~~~~~~~~~~~~~~~~

The project is configured to automatically download and build its own version of the ADIOS2 library. However, if you have another version of ADIOS2 already installed globally on your system, the runtime linker might mistakenly load the system's version.
This can lead to ``undefined symbol`` errors if the system's ADIOS2 was built with a different compiler than the one used for this project, or with an incompatible MPI implementation.

If you have ParaView installed, it often includes its own version of ADIOS2 which may conflict with the project's custom-built ADIOS2.

.. note::

   The built-in ADIOS2 is installed into ``adios2-<config>-<version>`` inside
   the build directory, where ``<config>`` is ``cuda`` for a CUDA-enabled build
   (see `CUDA Architecture for the ADIOS2 Build`_) and ``cpu`` otherwise, with
   ``-serial`` appended in a ``WITH_MPI=OFF`` build. A CUDA-enabled ADIOS2
   cannot be reused by a CPU build, and a serial one exports different Fortran
   bindings, which is why each combination is kept apart. Adjust the paths below
   to match your build.

Prepending to LD_LIBRARY_PATH
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The safest way to prioritise your project's ADIOS2 while keeping access to other system libraries:

1. Navigate into your build directory:

   .. code-block:: bash

      cd <path-to-your-build-directory>

2. Run commands by prepending the project's ADIOS2 library path:

   .. code-block:: bash

      # For test suite
      LD_LIBRARY_PATH=./adios2-cpu-v2.12.1/lib:$LD_LIBRARY_PATH ctest

      # For running with mpirun
      LD_LIBRARY_PATH=./adios2-cpu-v2.12.1/lib:$LD_LIBRARY_PATH mpirun -np 2 ./bin/xcompact <input_file>

Full Replacement (Aggressive Isolation)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If you continue to experience conflicts even with prepending, you can completely replace ``LD_LIBRARY_PATH``:

.. code-block:: bash

   # From build directory - replaces LD_LIBRARY_PATH entirely
   LD_LIBRARY_PATH=./adios2-cpu-v2.12.1/lib mpirun -np 2 ./bin/xcompact <input_file>

When to use this:

- When prepending doesn't resolve the conflict
- When you're certain your build uses RPATH for other dependencies (typical with modern CMake)

Caution:

- This removes all other paths from ``LD_LIBRARY_PATH``
- Only use if you understand your executable's dependency structure
- Your MPI, system libraries, etc. should be found via RPATH or system default paths

Verifying Your Installation
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The simplest way to verify your ADIOS2 installation is to run the test suite:

.. code-block:: bash

   ctest

This will run a set of tests including ADIOS2 functionality tests. Look for passing tests related to checkpoint I/O and ADIOS2 operations.

You can also verify functionality by:

1. Creating a checkpoint namelist in your input file
2. Running a simulation with checkpointing enabled
3. Checking that checkpoint files are correctly generated in your output directory

If you encounter errors about missing libraries at runtime, check that the correct library path is set and that compatible MPI libraries are being used by both x3d2 and ADIOS2.

Troubleshooting
~~~~~~~~~~~~~~~

Checking Library Dependencies
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

If you encounter issues with ADIOS2 libraries, you can check which libraries x3d2 is actually using with the ``ldd`` command:

.. code-block:: bash

   ldd ./build/bin/xcompact | grep adios2

This will show all the ADIOS2 libraries being loaded and their paths. Make sure they point to the expected location (either your system libraries or the custom-built ones).

Common issues include:

- Wrong ADIOS2 library is being loaded (system instead of custom or vice versa)
- MPI library mismatch between ADIOS2 and x3d2
- Missing libraries (shown as "not found")

Enabling GPU-Aware ADIOS2 I/O
-----------------------------

When running on NVIDIA GPUs, x3d2 can hand fields to ADIOS2 directly from GPU memory for checkpoints and snapshots. Each field is packed into its output layout by a GPU kernel, replacing the reordering and repacking the host-staged path does on the CPU.

This does not remove the device-to-host transfer. Output files live on the host file system, so ADIOS2's BP5 engine copies each packed GPU buffer into its host serialisation buffer during ``Put``, and the same volume of data crosses PCIe as with host-staged output. The saving is the CPU work and host memory traffic around that copy.

Requirements
~~~~~~~~~~~~

GPU-aware ADIOS2 I/O requires:

- ``ENABLE_BACKEND=CUDA``; configuring fails with any other backend, including
  ``OMP_TGT``, which reaches ADIOS2 through the host-staged path even when
  linked against a CUDA-enabled ADIOS2
- The NVHPC (or PGI) Fortran compiler
- ADIOS2 built with CUDA support (``-DADIOS2_USE_CUDA=ON``)

When using the built-in ADIOS2 (default), the build system builds ADIOS2 with CUDA support for any NVHPC/PGI GPU build.

Build Configuration
~~~~~~~~~~~~~~~~~~~

To enable GPU-aware I/O, select the CUDA backend and enable both ADIOS2 options:

.. code-block:: bash

   cmake .. -DENABLE_BACKEND=CUDA -DWITH_ADIOS2=ON -DWITH_ADIOS2_GPU_AWARE=ON

Using a System ADIOS2 with CUDA Support
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If you have a system ADIOS2 installation that was built with ``-DADIOS2_USE_CUDA=ON``, you can use it directly:

.. code-block:: bash

   cmake .. -DENABLE_BACKEND=CUDA -DWITH_ADIOS2=ON -DUSE_SYSTEM_ADIOS2=ON -DWITH_ADIOS2_GPU_AWARE=ON

The build system will verify that the ``adios2::core_cuda`` target is available and report an error if it is not.

How Fields Are Written
~~~~~~~~~~~~~~~~~~~~~~

Snapshots and checkpoints use the GPU-aware path when every field to write lives in device memory and no output stride is set. Strided snapshots, and any field the backend cannot pack on the device, go through the host-staged path instead.

For each field, one kernel packs the solver's padded, direction-ordered storage into a contiguous buffer of the field's true extent. The same kernel converts to single precision when ``snapshot_sp`` is set. The buffer belongs to the open output file and is reused, so no device memory is allocated per write.

ADIOS2 2.12's BP5 engine copies GPU buffers to host during each ``Put``, even when a deferred put is requested, so puts are synchronous and one staging buffer serves every field.

The staging buffer adds device memory equal to one output field of the local subdomain, for example 128 MiB for a 256³ double-precision field on one rank.

At startup, rank 0 prints ``ADIOS2 GPU write mode: ...``, which confirms whether the GPU-aware path is active.

Expected Performance
~~~~~~~~~~~~~~~~~~~~

The gain grows with output frequency and with the cost of CPU-side copies on the host. Strided snapshots take the host-staged path and see no gain. Checkpoints are never strided and always benefit.

As an example, a 256³ Taylor–Green vortex with IBM in double precision, run for 20 steps on one RTX A4000 with a snapshot every step at ``output_stride = 1, 1, 1`` and a checkpoint every 5 steps:

.. list-table::
   :header-rows: 1
   :widths: 40 20 20 20

   * - Run
     - Total (s)
     - I/O (s)
     - Peak GPU memory (MiB)
   * - Solver only, no output
     - 29.2
     - n/a
     - 3621
   * - Host-staged output
     - 76.6
     - 47.3
     - 3621
   * - GPU-aware output
     - 52.6
     - 23.4
     - 3879

I/O time roughly halves, and one snapshot step goes from about 1.5 s to 0.58 s. The time ADIOS2 spends writing the file is the same in both runs. With ``output_stride = 2, 2, 2`` in the same case, the gain is about 5%, all from the checkpoints.

Runtime Options
~~~~~~~~~~~~~~~

The ADIOS2 backend reads these environment variables when the first writer starts, and rank 0 prints the selected options. ``X3D2_NVTX`` is read separately, the first time an NVTX range is emitted.

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Variable
     - Default
     - Effect
   * - ``X3D2_ADIOS2_GPU_WRITE_MODE``
     - ``auto``
     - ``auto`` (or ``gpu``) writes from device memory when possible. ``host`` always copies fields to host first, for example to compare the two paths.
   * - ``X3D2_ADIOS2_IO_BENCH``
     - ``0``
     - ``1`` times ``Put`` and ``EndStep`` for every output step (maximum over ranks) and prints a summary with throughput when the file closes. The first two steps of each file are left out of the summary, since they include one-off setup.
   * - ``X3D2_NVTX``
     - ``1``
     - Emits NVTX ranges for Nsight Systems: ``ADIOS2_Put``, ``ADIOS2_EndStep`` and ``ADIOS2_DevicePack`` on the GPU-aware path, ``IO_HostStage`` and ``IO_HostPack`` on the host-staged path. CUDA builds with ADIOS2 only.

Boolean options accept ``1/0``, ``true/false``, ``yes/no`` and ``on/off``. For example, to benchmark snapshot output:

.. code-block:: bash

   X3D2_ADIOS2_IO_BENCH=1 mpirun -np 4 ./bin/xcompact <input_file>

Profiling Output with Nsight Systems
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

CUDA builds with ADIOS2 label each output step with NVTX ranges, so the two write paths can be compared on a timeline:

.. code-block:: bash

   nsys profile -t cuda,nvtx -o gpu_io mpirun -np 1 ./bin/xcompact <input_file>
   nsys-ui gpu_io.nsys-rep

Each output step appears as ``ADIOS2_I/O_Step``. On the GPU-aware path it contains a short ``ADIOS2_DevicePack`` kernel and an ``ADIOS2_Put`` per field. The Put is mostly ADIOS2's device-to-host copy. On the host-staged path it contains ``IO_HostStage`` (device-to-host copy and reordering on the CPU) and ``IO_HostPack`` (copy into the write buffer) per field, then ``ADIOS2_Put``. Both end with ``ADIOS2_EndStep``, where ADIOS2 writes the file.

To compare the paths with a GPU-aware build only, profile a second run with ``X3D2_ADIOS2_GPU_WRITE_MODE=host``.

Configuring Single Precision Mode
---------------------------------

x3d2 can be compiled to use single precision (32-bit) floating-point numbers as the default precision for all calculations, which can provide performance benefits and memory savings on some hardware.

Enabling Single Precision
~~~~~~~~~~~~~~~~~~~~~~~~~

To compile x3d2 in single precision mode, use the ``SINGLE_PREC`` CMake option:

.. code-block:: bash

   -DSINGLE_PREC=ON

This will define the ``SINGLE_PREC`` preprocessor macro, causing the code to use single precision (``real32``) as the default floating-point type throughout the application.

Single Precision and Snapshot Files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

IO precision depends on two factors:

1. Compile-time precision (``-DSINGLE_PREC=ON``): Controls simulation precision. All I/O (checkpoints and snapshots) uses the simulation precision.

2. Runtime snapshot precision (``snapshot_sp=.true.`` in input file): Only available when compiled in double precision. Converts snapshots to single precision while keeping simulation and checkpoints in double precision.

Available combinations:

- Double precision simulation (default): checkpoints in double precision, snapshots configurable via ``snapshot_sp``
- Single precision simulation (``-DSINGLE_PREC=ON``): all I/O in single precision, ``snapshot_sp`` ignored

Debugging the CUDA Backend
--------------------------

FP Exception Trapping
~~~~~~~~~~~~~~~~~~~~~~

The NVHPC debug build omits ``-Ktrap=fp`` by default. Because it traps floating-point exceptions 
process-wide, benign FP operations inside linked libraries (for example cuFFTMp's PTX-JIT during 
Poisson plan creation, or HPC-X/UCX in ``ucp_worker_iface_open`` during ``MPI_Init``) can raise 
a fatal ``SIGFPE`` that is unrelated to x3d2. To enable trapping when hunting a genuine FP bug 
in x3d2's own kernels, use the ``CUDA_DEBUG_FP_TRAP`` CMake option:

.. code-block:: bash

   -DCUDA_DEBUG_FP_TRAP=ON
