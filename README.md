<p align="center">
<a href="https://cppaw.org">
<img src="src/Docs/Figs/PAWlogo/paw_github.svg" width="300" title="cppaw.org">
</a>
</p>
<p align="right"> 
  <a href="https://www.gnu.org/licenses/gpl-3.0"><img src="https://img.shields.io/badge/License-GPLv3-blue.svg" alt="License: GPLv3"></a>
</p>

# CP-PAW code package

See https://cppaw.org for further information (Currently, the
description on https://cppaw.org refers to an older release and does
not apply to the present implementation.)

## `cp-paw-nvhpc` development features

> [!WARNING]
> The NVIDIA accelerator paths and the Skala functional on this branch are
> experimental. CPU fallbacks remain available, and optional accelerator
> features are either selected by a dedicated build target or guarded by a
> run-time switch. Validate energies, forces, stress, and parallel parity for
> the intended system before using these paths for production calculations.

This branch remains fully usable without an NVIDIA GPU, CUDA, or the NVIDIA
HPC SDK. The standard `dbg`, `fast`, and `fast_parallel` binaries retain the
main-branch dependency set and are built first. Use
`CPPAW_INSTALL_NVHPC=no ./paw_install` for a strictly GPU-free installation.
Skala is also disabled by default; its CPU-only binaries have separate
`skala_cpu_fast*` target and executable names. CI builds and runs both serial
and MPI GNU configurations without NVIDIA libraries and checks their dynamic
dependencies.

The build system detects the NVIDIA HPC SDK, CUDA, and individual libraries
instead of assuming that every NVIDIA installation provides the same stack.
With the installer's default `auto` policy, unavailable optional targets are
skipped. Set an installer option to `require` to turn a missing dependency or
failed build into an installation error.

### NVIDIA build profiles

The normal user interface has three build profiles. Library-by-library targets
remain available for development and reproducible profiling, but are not
separate recommended CP-PAW variants.

| Profile | Purpose | Main libraries |
| --- | --- | --- |
| `nvhpc_fast*` | NVIDIA CPU build | NVPL BLAS, LAPACK, and FFTW when available |
| `nvhpc_gpu_fast*` | Recommended NVIDIA GPU build | cuBLAS, cuSOLVER, native cuFFT, OpenACC residency |
| `nvhpc_gpu_profile*` | Instrumented form of the recommended GPU build | same as `nvhpc_gpu_fast*` plus accelerator telemetry |

The GPU executable provides three run-time modes through `CPPAW_GPU_MODE`:

- `resident` is the default and keeps wavefunctions, projections, and selected
  work arrays on the GPU across neighboring operations. On one MPI rank it
  also uses the native full-grid 3-D cuFFT path with device-side mapping.
- `transfer` keeps cuBLAS and cuSOLVER available but disables the broad
  residency and native 3-D FFT defaults. It is the main comparison and
  compatibility mode.
- `off` disables the explicit cuBLAS, cuSOLVER, and native cuFFT paths in the
  same executable. Use `nvhpc_fast*` for a clean CPU performance reference.

```sh
# CPU and recommended GPU release builds
CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_fast -j16 -z
CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_fast -j16 -z
CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_fast_parallel -j16 -z

# Same GPU profile with instrumentation
CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_profile -j16 -z
```

The `resident` defaults use a cuBLAS offload threshold of `1e7`, cuSOLVER for
supported problems of size 256 or larger, and Gram-Cholesky at size 4096 or
larger. CUDA 13 FP64 Ozaki emulation remains disabled until
`CPPAW_CUBLAS_FP64_EMULATION=1` is set.

The profile names describe user intent rather than every linked library
combination. Use the profiling harness to compare them for the intended
system and hardware.

**Optional Libxc on NVIDIA GPUs.** CPU builds can use an ordinary CPU-only
Libxc and need no CUDA runtime. To add device evaluation to an NVHPC build,
install Libxc 7.1 or later in a separate prefix with the matching Fortran
compiler and CMake options `-DENABLE_FORTRAN=ON -DENABLE_CUDA=ON -DMAXORDER=3`.
Point `PKG_CONFIG_PATH` at that installation and set `CPPAW_USE_LIBXC_CUDA=yes`
when building CP-PAW. Link only this Libxc and its Fortran interface. If it is
a shared build, its library directory must also be on the runtime search path.

At run time, `CPPAW_LIBXC_DEVICE=cuda` selects batched energy and first
derivatives on the smooth grid for supported Libxc LDA/GGA functionals.
The default is `cpu`. `CPPAW_GPU_MODE=off` also disables this path.
PAW one-center evaluations use host handles from the same library. Where the
one-center expansion requests third derivatives, the chosen functional must
provide KXC. This switch does not accelerate native functionals or PyTorch.
On a GPU, run `make -f Makefile -f ../../tests/unittests/libxc_device/driver.mk libxc-device-test`
in the configured build directory to compare the host and device paths.

Advanced targets include `nvhpc_gpu_acc_*` for the unconfigured combined
libraries, `nvhpc_gpu_acc_residency_profile*` for the earlier focused-residency
experiments, and individual cuBLAS, cuSOLVER, cuFFT, cuFFTW, NVLAMATH, and
NVBLAS targets. `nvhpc_gpu_all_*` is an integration test that additionally
links cuFFTW and NVLAMATH. It is an integration configuration, not a
fastest-library preset.
NVBLAS remains separate because it interposes the host BLAS interface.

The combined GPU sources also contain the optional OpenACC Skala native-grid
back-projection. FTorch/LibTorch can be composed with every build profile.

The all-library builds do not add cuFFTMp, cuBLASMp, cuSOLVERMp, cuEST, or
ALCHEMI. In particular, the Ozaki implementation described below uses the
CUDA 13 cuBLAS API and has no cuEST dependency.

### CUDA 13 FP64 Ozaki emulation

CUDA 13.0 Update 2 introduced a cuBLAS fixed-point emulation API for FP64
matrix operations. CP-PAW detects this API with a compile probe and, when it is
available, compiles an opt-in dynamic-mantissa Ozaki path into every explicit
cuBLAS target. Older CUDA toolkits and unsupported operations continue to use
native FP64 without another source or link dependency.

```sh
export CPPAW_CUBLAS_FP64_EMULATION=1
export CPPAW_CUBLAS_FP64_STRATEGY=performant
export CPPAW_CUBLAS_FP64_WORKSPACE_MB=2048
```

Safe per-kernel defaults after the main switch is enabled are
`CPPAW_CUBLAS_FP64_DGEMM=1`, `CPPAW_CUBLAS_FP64_ZGEMM=1`, and
`CPPAW_CUBLAS_FP64_ZHERK=0`. Dynamic mantissa control, the `performant`
dispatch strategy, and one persistent 2048 MiB cuBLAS workspace are used. The
workspace is rebound after stream changes. `CPPAW_CUBLAS_FP64_STRATEGY=eager`
is intended for capability and correctness checks rather than routine use.

Set `CPPAW_CUBLAS_FP64_TELEMETRY=1` to record whether each selected operation
used emulation, fell back to native FP64, or could not report its mode. Set
`CPPAW_CUBLAS_FP64_CHECK=1` for machine-readable energy, orthonormality, force,
stress, and k-point validation data. These diagnostics synchronize additional
GPU work and should be disabled for timing runs. The complete switch reference
and the 1024/2048/4096-band validation driver are documented in
[`tests/profile/README.md`](tests/profile/README.md) and implemented by
[`tests/profile/si64/run_ozaki_bands.sh`](tests/profile/si64/run_ozaki_bands.sh).

### Experimental Skala 1.1 PAW functional

The optional Skala path uses FTorch and LibTorch to evaluate a TorchScript
Skala 1.1 model on CP-PAW's native smooth grid and atom-centered PAW grids. It
assembles each atom block as smooth plus the sum of all relevant all-electron
minus pseudo source contributions, including periodic images, before model
inference. Frozen-core positive tau is included as well. Energy partition
weights and the independently constructed self-image descriptor window are
distinct. This is a PAW-specific integration, not a literal copy of CP2K's GAPW
implementation.

In `!CONTROL !DFT`, `VDW=F` (default) disables dispersion. `VDW=BJ` selects
Grimme D3 with Becke-Johnson damping for energies, nuclear forces and cell
stress. Build with `CPPAW_USE_D3BJ=1` and an `s-dftd3` installation visible
to `pkg-config`. Other builds do not link this library.

For NVIDIA OpenACC builds, use an s-dftd3 installation without GNU OpenMP
(Meson option `-Dopenmp=false`). Some GNU OpenMP libraries also supply an
OpenACC profiling hook that aborts NVIDIA runtime initialization. Set
`PKG_CONFIG_PATH` to the compatible installation's `lib/pkgconfig` directory.
The D3 correction runs on the host. This does not disable CP-PAW GPU kernels.

With a Skala block, `VDW=BJ` uses B3LYP BJ parameters as in the
[Skala paper, Appendix D.2](https://arxiv.org/html/2506.14665v6#A4.SS2).
`VDW=T` instead uses the B3LYP zero-damping parameters for comparison.
This is not a separate fit for Skala. Neither option depends on `APPLY`.
Conventional PBE (`TYPE=10`) retains the original implementation for `VDW=T`.
Native SCAN uses the SCAN parameter set for the selected damping. For
other combinations such as Libxc, supply the matching
`VDW-FUNCTIONAL='name'` when no automatic match exists. A missing parameter
set is an error. The optional three-body term is off by default. Do not add a
second dispersion correction in post-processing.

The revised periodic partition sums compact, translated Becke seeds over all
images in their support. Its force and strain derivatives include the cell
dependence of the smooth image cutoffs. `RADIALPOINTS`, `LEBEDEVEXACTNESS`,
`LEBEDEVORIENTATIONS` and `IMAGESHELLS` control distinct convergence parameters;
the native density grid additionally depends on `EPWPSI` and `CDUAL`. With
`CHECK=T`, independent reciprocal/PAW-overlap electron counts distinguish
normalization errors from atom-grid quadrature errors. Details and model-free
tests are in [`tests/unittests/skala_reconstruction/README.md`](tests/unittests/skala_reconstruction/README.md).

Geometry-only partition derivatives are reused between electronic steps at
fixed geometry. `CPPAW_SKALA_PARTITION_CACHE_MB` limits cached array storage
per MPI rank (default 256 MiB); `0` selects the original recomputation path.
Blocks that exceed the remaining budget, or cannot be allocated, use that
same fallback. Atom/cell, point-grid, image-shell and force/stress-mode changes
invalidate the cache. Densities, model adjoints and forces are never cached.
`CHECK=T` reports hits, misses and the summed cache payload across ranks.

A separate source-geometry cache retains AE/pseudo partial-wave values,
Cartesian gradients and, when forces or stress are requested, Hessians at
the relevant periodic source images. Frozen-core fields and their spatial
derivatives are retained too. `CPPAW_SKALA_SOURCE_CACHE_MB` sets its independent
per-rank array budget (default 256 MiB, `0` disables it). Geometry, grid,
setup and derivative-mode changes invalidate these entries. Density-matrix
contractions and all reverse contributions are recomputed with current inputs.
This is a host-memory cache, not additional GPU residency. It stores complete
rows up to the available budget. Uncached rows or allocation failure select
direct evaluation without changing the model.

`CPPAW_SKALA_SOURCE_FWD_ACC=1` independently enables an experimental OpenACC
forward reconstruction. It contracts the current real-symmetric part of each
complex density matrix with cached AE/pseudo partial-wave values and gradients,
adds the frozen-core correction and returns density, gradient and kinetic-energy
density for the two spin channels. Source and periodic-image accumulation order
is preserved. `CPPAW_SKALA_SOURCE_FWD_ACC_MB` bounds the explicit device array
payload per source/block call (default 256 MiB, `0` disables offload), and
`CPPAW_SKALA_SOURCE_FWD_ACC_MIN_ROWS` defaults to 4096. Uncached or uncovered
rows are evaluated on the CPU. CPU-only builds retain their original path.
The forward switch can be combined with source reverse offload below. Both
switches default to off. `CHECK=T` reports `SOURCE GPU FORWARD ROWS` separately
from reverse coverage. Profile records `ACC_COPY_SKALA_FWD_GEOM`,
`ACC_COPY_SKALA_FWD_INPUT`, `SKALA_SOURCE_FWD_DEVICE` and
`ACC_COPY_SKALA_FWD_OUT` separate explicit transfers and kernel execution.
Their dimensions are covered rows, partial-wave channels, image entries and
transferred wave components. The forward path transfers only four components
(value and gradient). If the host cache also holds Hessians for force or stress
evaluation, a temporary contiguous buffer packs those four components without
changing the original cache. `SKALA_SOURCE_FWD_PACK` records this host packing
time separately. The packed host buffer is bounded by the same device payload
limit but uses additional host memory. By default geometry is transferred per
call. The extra host field buffer holds ten doubles
per atom-grid point, plus the current source's covered-row output. Neither
source device budget caps total host memory or the inference workspace.

`CPPAW_SKALA_SOURCE_FWD_RESIDENT_MB` optionally retains this forward geometry
across electronic steps (default `0`, disabled). It is a separate, shared
per-rank pool for the explicit GPU payload of all resident source/block entries,
not a budget per entry. Each entry owns an equally sized host backing copy.
Complete covered prefixes are admitted while the pool has room. Entries that
do not fit use the ordinary transfer path with unchanged GPU row coverage.
Values, gradients, frozen-core fields and row/image offsets are retained,
but Hessians, density matrices, model outputs and adjoints are not. The current
density matrix and reconstructed fields are transferred on every call.
Geometry, setup and derivative-mode changes or cache destruction release the
corresponding device entry. A device change rebuilds it on the selected GPU.
This switch requires forward offload and does not enable reverse residency.
`SOURCE GPU REUSED ROWS` counts warm hits only. The profile event
`ACC_PRESENT_SKALA_FWD_GEOM` includes both newly admitted and reused entries,
whereas `ACC_COPY_SKALA_FWD_GEOM` counts actual explicit uploads, including
initial population and transient fallbacks. CPU-only builds ignore the pool.
Keep additional memory headroom for the model and other resident PAW arrays.

An experimental OpenACC source reverse path is enabled explicitly with
`CPPAW_SKALA_SOURCE_BACK_ACC=1`. It batches complete cached rows for the
density-matrix, source-coordinate and source-image strain contractions.
`CPPAW_SKALA_SOURCE_BACK_ACC_MB` bounds the geometry, adjoint and scratch
array payload per call and rank (default 256 MiB, `0` disables offload).
These source budgets do not cap LibTorch/model workspace, other PAW arrays or
total memory. Leave additional headroom, especially for concurrent fine-grid
jobs on unified-memory GPUs where host and device allocations share capacity.
`CPPAW_SKALA_SOURCE_BACK_ACC_MIN_ROWS` defaults to 4096. Rows outside either
cache or device budget follow the unchanged host path, as do CPU-only builds.
`CPPAW_SKALA_SOURCE_BACK_ACC_TILE_ROWS` selects a positive tile size (default
128). Larger tiles reduce kernel launches and host-update calls while keeping
the original row summation order. Their larger scratch arrays count against
the same device budget and can reduce offloaded coverage or select fallback.
This tuning switch does not change the default or retain geometry across steps.
With `CHECK=T`, `SOURCE GPU REVERSE ROWS` reports actual offloaded coverage.
Profile builds separate source geometry input (`ACC_COPY_SKALA_SOURCE_GEOM`),
changing density-matrix/adjoint input (`ACC_COPY_SKALA_SOURCE_INPUT`), device
execution (`SKALA_SOURCE_DEVICE`), row-result transfer
(`ACC_COPY_SKALA_SOURCE_OUT`) and ordered host accumulation
(`SKALA_SOURCE_HOST_SUM`). Transfer records count explicit array payloads,
not measured hardware traffic. Input times include associated device
allocation, and these phase records exclude final deallocation. Record
dimensions are covered rows, partial-wave channels, cached image entries and
tile rows. They are nested inside the existing source-adjoint total and must
not be added to it. Geometry is still transferred per call, not retained
across electronic steps.
The geometry is transferred once per source/block reverse call and reused
across its tiles. It is not yet resident across electronic steps. This path
is off by default and independent of the inference device and smooth-grid
backprojection switch. Compiler, numerical and performance validation must
precede any default change.

`LEBEDEVEXACTNESS` requests a minimum algebraic exactness, not a point count.
The supported rules now extend through 65: 53 uses 974 angular points, 59 uses
1202, and 65 uses 1454 per radial shell and orientation. A request of 64 selects
65 automatically. The default remains 53; higher resolution must be checked
for the system of interest. Rule provenance and tests are documented in
[`LEBEDEV.md`](tests/unittests/skala_reconstruction/LEBEDEV.md).

The once-per-atom linear one-center checks under `CHECK=T` cap their requested
angular exactness at `2*lmax+2`, sufficient for the partial-wave density and
Cartesian-gradient products. They retain the setup radial grid and report the
model's unchanged angular request separately. This cap never changes the
nonlinear Skala model grid, its partition, energies, or derivatives.

The CO2, NH3 and urea integration probes are described in
[`tests/fulltests/skala_crystals/README.md`](tests/fulltests/skala_crystals/README.md).
These probes test execution and diagnostic consistency, not scientific
validation of the experimental functional.

Skala consumes the density, its gradient, and the positive kinetic-energy
density. CP-PAW constructs the corresponding generalized Kohn-Sham scalar and
positive-tau operators, one-center contributions, and the spatial derivatives
needed for analytic forces and stress. Higher spatial derivatives enter those
operator and moving-grid contractions even though the model input itself does
not contain a density Hessian.

For a CPU-only installation, provide a CPU PyTorch or LibTorch package, build
the pinned FTorch bridge with the same GNU Fortran compiler as CP-PAW, and ask
the installer for the separate Skala binaries:

```sh
FC=gfortran src/Buildtools/paw_skala_setup.sh --device cpu --download-model
CPPAW_INSTALL_NVHPC=no CPPAW_INSTALL_SKALA_CPU=require ./paw_install
```

On Linux, Skala builds using OpenBLAS require its static development archive
(`libopenblas.a`, including LAPACK). The build keeps these symbols private to
CP-PAW so they cannot collide with LibTorch's embedded BLAS. Ordinary builds
without Skala retain their existing BLAS linking. See the
[bridge documentation](src/SkalaBridge/README.md) for the ABI requirements.

The `paw_install` command creates `bin/skala_cpu_fast/paw_skala_cpu_fast.x` and
`bin/skala_cpu_fast_parallel/ppaw_skala_cpu_fast.x`. It never downloads
PyTorch, LibTorch, FTorch, or a model; dependency setup remains an explicit
preceding step. A CUDA bridge can instead be composed with an NVIDIA target:

```sh
src/Buildtools/paw_skala_setup.sh --device cuda --download-model
CPPAW_USE_SKALA_FTORCH=yes \
CPPAW_SKALA_FTORCH_ROOT="$PWD/bin/skala_ftorch_cuda" \
  src/Buildtools/paw_build.sh -c nvhpc_skala_grid_acc_fast -j16 -z
```

The public `nvhpc_gpu_*` and advanced `nvhpc_gpu_acc_*`/`nvhpc_gpu_all_*`
builds contain the same OpenACC kernel. At run time it remains disabled by default. Set
`CPPAW_SKALA_GRID_BACK_ACC=1` to keep the smooth adjoint grids resident across
all atom blocks and offload their native-grid back-projection. The default
`CPPAW_SKALA_GRID_BACK_ACC_MIN_POINTS=32768` avoids small grids; set it to `1`
for correctness and instrumentation runs. The input batches are copied once
per atom, while the output grids cross the host/device boundary only at the
beginning and end of the full back-projection phase. Force and stress
derivative contractions remain on the CPU. Without OpenACC support, or with
the switch unset, the same source uses its CPU batch implementation and adds
no CUDA dependency.

The dedicated `nvhpc_skala_grid_acc_*` target changes only the native-grid
back-projection and retains the normal host FFT provider. NVHPC installations
with bundled NVPL FFTW satisfy that dependency directly; on x86 systems
without NVPL, make a conventional FFTW3 installation visible through
`pkg-config` and the dynamic loader, for example with `PKG_CONFIG_PATH` and
`LD_LIBRARY_PATH`.

NVHPC normally targets the CUDA toolkit bundled with the selected compiler.
If a cluster driver supports only an older installed toolkit, set
`NVHPC_CUDA_HOME` before a clean build so every OpenACC object and the final
executable use that compatible toolkit. For example, an NVHPC 26.5 compiler
can target a co-installed CUDA 12.4 toolkit with
`NVHPC_CUDA_HOME=/opt/nvidia/hpc_sdk/Linux_x86_64/24.5/cuda/12.4`. A CUDA
FTorch bridge should be built against the same CUDA major/minor version.

The functional is selected in the input with a `!SKALA` block. The conservative
starting point evaluates the Skala path while keeping CP-PAW's conventional XC
operator active:

```text
!SKALA
 MODEL='path/to/skala-1.1-rev1.fun'
 DEVICE='CPU'
 RADIALPOINTS=200
 LEBEDEVEXACTNESS=53
 LEBEDEVORIENTATIONS=1
 APPLY=F
 APPLYSMOOTH=T
 APPLYTAU=T
 APPLYONECENTER=T
 INTERPOLATEPARTITION=F
 DISTRIBUTEGPU=F
 CHECK=F
!END
```

`APPLY=T` enables the experimental electronic operator. CUDA inference runs on
the MPI root by default because that is the reproducible multi-rank mode for
the current float32 model; `DISTRIBUTEGPU=T` is experimental. `CHECK=T` enables
variational diagnostics and should be used for correctness runs. Complete
setup notes, SCF cautions, quadrature guidance, force/stress finite-difference
drivers, MPI and k-point validation, and the exact field contract are in
[`src/SkalaBridge/README.md`](src/SkalaBridge/README.md).

### Profiling and validation

Profiling builds record FFT, BLAS/LAPACK, accelerator, MPI transpose, transfer,
residency, and Skala phase data in `cppaw_accel_profile*.csv`. The Si64 harness
can compare CPU and GPU configurations and emit machine-readable TSV plus
Markdown summaries. These cases are intentionally outside the default test
suite and make no general performance guarantee.

```sh
src/Tools/Scripts/paw_gpu_capabilities.sh
cd tests/profile/si64
NSTEPS=1 ./run_gpu_exploration.sh
```

See [`tests/profile/README.md`](tests/profile/README.md) for the build/case
matrix, run-time switches, correctness checks, and interpretation of profiler
columns.


# Configuration and Installation instructions


> [!IMPORTANT]
> The installation instructions are for the current version of the CP-PAW code. The instructions may not be applicable to older versions of the code. Installation process is under current development. Please report any issues to the developers.

## Requirements

- fortran compiler (e.g. gfortran, ifort; NVIDIA HPC SDK/nvfortran is supported)
- pkg-config, latexmk, GNU Make (version 4.3 or later)
- bash, cpp, ar
- tex (latex) distribution (e.g. TeX Live) 
- LAPACK, BLAS, FFTW3, MPI (optional), LIBXC (optional)
- optional NVIDIA HPC SDK and CUDA libraries, as summarized in the
  [`cp-paw-nvhpc` development features](#cp-paw-nvhpc-development-features)
  section above
- optional CMake, Python, and a separately installed CPU or CUDA
  PyTorch/LibTorch package for the Skala bridge; the setup helper fetches the
  pinned FTorch source but does not install PyTorch or LibTorch
- tools: xmgrace, gnuplot, avogadro1

## Installation

1. Download the cppaw distribution from [Github](https://github.com/cp-paw/cp-paw).
2. Unpack the distribution in a directory. I will refer to this directory as the base directory.
3. Add the following lines to your profile (e.g. ~/.zshrc, ~/.bashrc, ~/.profile). Replace the definition of `PAWDIR` by the name of the base directory.
   ```
   export PAWDIR="path to your cppaw distribution"
   export PATH=${PAWDIR}/bin/fast:${PAWDIR}/bin/fast_parallel:${PAWDIR}/bin/dbg:${PATH}
   ```
4. Execute the following commands in the base directory:
   ```
   ./paw_install
   ```
   This always builds the conventional `dbg`, `fast`, and `fast_parallel`
   binaries. To disable discovery and construction of every NVIDIA-specific
   variant explicitly, use:
   ```
   CPPAW_INSTALL_NVHPC=no ./paw_install
   ```
   A CPU-only Skala bridge is independent of CUDA and the NVIDIA HPC SDK. After
   preparing it explicitly, request its separately named serial and MPI
   binaries with:
   ```
   FC=gfortran src/Buildtools/paw_skala_setup.sh --device cpu --download-model
   CPPAW_INSTALL_NVHPC=no CPPAW_INSTALL_SKALA_CPU=require ./paw_install
   ```
   `CPPAW_INSTALL_SKALA_CPU` defaults to `no`; `auto` builds the two targets
   only when `bin/skala_ftorch_cpu` already contains a complete bridge. The
   installer never downloads Torch or a model as a side effect.
   On systems where the NVIDIA HPC SDK is available, the installer will additionally try CPU/NVPL builds. Use:
   ```
   CPPAW_INSTALL_NVHPC=require ./paw_install
   ```
   to make those builds mandatory. The installer adds `nvhpc_gpu_fast*` only
   when CUDA, cuFFT, cuBLAS, and cuSOLVER are detected. Set
   `CPPAW_INSTALL_GPU_ACC=require` to make that profile mandatory. Individual
   and all-library targets are opt-in diagnostics; their installer switches
   are described in `tests/profile/README.md`.
   With `CPPAW_INSTALL_PROFILE=yes`, the installer also builds
   `nvhpc_gpu_profile*`. The legacy focused-residency profile is skipped by
   default and remains available with
   `CPPAW_INSTALL_GPU_RESIDENCY_PROFILE=yes`.
   The NVIDIA builds can also be selected directly:
   ```
   CPPAW_TOOLCHAIN=gnu src/Buildtools/paw_build.sh -c skala_cpu_fast
   CPPAW_TOOLCHAIN=gnu src/Buildtools/paw_build.sh -c skala_cpu_fast_parallel
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_fast
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_fast_parallel
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_fast
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_fast_parallel
   ```
   Profiling builds add CP-PAW hotspot instrumentation for FFT, BLAS/LAPACK-style kernels and MPI transposes:
   ```
   src/Buildtools/paw_build.sh -c profile
   src/Buildtools/paw_build.sh -c profile_parallel
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_profile
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_profile_parallel
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_profile
   CPPAW_TOOLCHAIN=nvhpc src/Buildtools/paw_build.sh -c nvhpc_gpu_profile_parallel
   ```
   Profiled runs write `cppaw_accel_profile.csv` in serial mode and
   `cppaw_accel_profile.rankNNNNN.csv` in parallel mode. Set
   `CPPAW_ACCEL_PROFILE_FILE=<prefix>` to choose another prefix, or
   `CPPAW_ACCEL_PROFILE=0` to disable collection. Fine-grained accelerator
   switches, thresholds, memory-mode experiments, and diagnostic build targets
   are documented in `tests/profile/README.md`.
   To include profile targets in the installer run:
   ```
   CPPAW_INSTALL_PROFILE=yes ./paw_install
   ```
   The installer compiles with `CPPAW_INSTALL_JOBS=16` by default; set another
   value if your build host needs a smaller or larger parallel make. Set
   `CPPAW_INSTALL_GPU_ALL=yes` to add the optional all-library GPU binaries, or
   `CPPAW_INSTALL_GPU_MEMORY_PROFILES=yes` to add the optional managed/unified
   GPU profile binaries.
   A reusable 64-atom periodic silicon profiling case is available under
   `tests/profile/si64`. It is intentionally not part of the default test
   suite:
   ```
   cd tests/profile/si64
   PAWX="mpirun -np 4 ../../../bin/nvhpc_profile_parallel/ppaw_nvhpc_profile.x" make all
   ```
   To try NVIDIA GPU BLAS interposition for the existing BLAS-3 calls, build an
   `nvhpc_nvblas_*` target and run the same case with `NVBLAS=yes`. The helper
   script `paw_nvblas.sh` creates an NVBLAS configuration file when
   `NVBLAS_CONFIG_FILE` is not already set:
   ```
   cd tests/profile/si64
   PATH="../../../bin/nvhpc_nvblas_profile_parallel:${PATH}" \
   PAWX="mpirun -np 4 ../../../bin/nvhpc_nvblas_profile_parallel/ppaw_nvhpc_nvblas_profile.x" \
   NVBLAS=yes make all
   ```
   To try NVLAMATH's LAPACK/cuSOLVER wrapper path for the existing LAPACK calls:
   ```
   cd tests/profile/si64
   PAWX="../../../bin/nvhpc_nvlamath_profile/paw_nvhpc_nvlamath_profile.x" \
   make all
   ```
   To try cuFFTW/cuFFT for CP-PAW's existing FFTW3 calls:
   ```
   cd tests/profile/si64
   PAWX="mpirun -np 4 ../../../bin/nvhpc_cufftw_profile_parallel/ppaw_nvhpc_cufftw_profile.x" \
   make all
   ```
   To try the native cuFFT/OpenACC 1-D FFT path:
   ```
   cd tests/profile/si64
   CPPAW_CUFFT_ACC=1 \
   PAWX="mpirun -np 4 ../../../bin/nvhpc_cufft_profile_parallel/ppaw_nvhpc_cufft_profile.x" \
   make all
   ```
   For explicit cuBLAS/OpenACC profiling without NVBLAS interposition:
   ```
   cd tests/profile/si64
   PAWX="mpirun -np 4 ../../../bin/nvhpc_cublas_acc_profile_parallel/ppaw_nvhpc_cublas_acc_profile.x" \
   make all
   ```
   For the recommended combined GPU residency profiling path:
   ```
   cd tests/profile/si64
   PAWX="../../../bin/nvhpc_gpu_profile/paw_nvhpc_gpu_profile.x" \
   make all
   ```
   To scan GPU/NVIDIA-library capabilities and run a short diagnostic matrix:
   ```
   src/Tools/Scripts/paw_gpu_capabilities.sh
   cd tests/profile/si64
   NSTEPS=1 ./run_gpu_exploration.sh
   ```
   The capability helper reports host FFTW library/include and BLAS/LAPACK
   availability plus current `recommended_*` case lists. On CUDA systems with
   cuFFT, cuBLAS, cuSOLVER, and a usable host numerical stack it points routine
   checks at `gpu_recommended`, `gpu_transfer`, and `gpu_off`. The
   standard, exploration, and overnight benchmark wrappers consume those
   recommendations through their `auto` case-list defaults.
   To force all native paths for diagnostics, add `CPPAW_CUFFT_ACC=1` and
   `CPPAW_CUSOLVER_ACC_MIN_N=1`.
   To inspect a benchmark matrix without starting CP-PAW runs, use the dry-run
   mode. It writes `metadata.txt` with the executable, MPI launcher, runtime
   environment, accelerator case variables, and planned command line for each
   selected case:
   ```
   cd tests/profile/si64
   DRY_RUN=yes CASES="gpu_resident_stack gpu_no_cufft" ./run_benchmark.sh
   ```
   For explicit cuSOLVER/OpenACC dense eigensolver profiling:
   ```
   cd tests/profile/si64
   CPPAW_CUSOLVER_ACC_MIN_N=1 \
   CPPAW_CUSOLVER_ACC_CHECK=1 \
   PAWX="../../../bin/nvhpc_cusolver_acc_profile/paw_nvhpc_cusolver_acc_profile.x" \
   make all
   ```
5. If this does not work, the defaults in the parmfile may not be suitable for your system. In this case, copy the default parmfile to the base directory and edit it.
   ```
   cp src/Buildtools/defaultparmfile ./parmfile
   ```
6. After editing the parmfile open `paw_install` and add `-f parmfile` as argument for `paw_build.sh`:
   ```
   src/Buildtools/paw_build.sh -f parmfile -c fast 
   src/Buildtools/paw_build.sh -f parmfile -c fast_parallel
   ```
7. Consult the manual `doc/manual.pdf` for further information.

## Optional native SCAN functional

The native Fortran SCAN kernel can use the same joint periodic PAW
reconstruction and adjoint as Skala. It requires neither a model file nor
PyTorch, FTorch, LibXC or a GPU at runtime. A conventional `fast` or
`fast_parallel` build includes this opt-in path.

```text
!DFT TYPE=10
 !SCAN RADIALPOINTS=200 LEBEDEVEXACTNESS=53 CHECK=T !END
!END
```

Here `TYPE=10` selects the PBE reference for atomic setup construction.
The `SCAN` block replaces the solid or molecule XC energy and its complete
operator, including the positive kinetic-energy-density contribution.
It does not add SCAN on top of PBE. Collinear spin-polarized calculations
are supported. Native SCAN atomic setup generation is not provided.
The native kernel was contributed by Konstantin Tamoev and implements
[SCAN exchange and correlation](https://doi.org/10.1103/PhysRevLett.115.036402).
The verification drivers use the setup definitions in the supplied structure,
including built-in IDs or complete `!SPECIES!AUGMENT` blocks. They do not attach
the historical `PARMS_STP` file, which did not override the built-in setups.

For experimental noncollinear SCAN without spin-orbit coupling, select
`NSPIN=3` in the structure and `MULTICOLLINEAR=T` in the SCAN block.
The default spin integration uses Lebedev directions. The alternative
`SPINQUADRATURE='POLAR_IBP'` integrates the projected response by parts
in a local spin frame, including the derivative of this frame.
`SPINPOLARPOINTS` counts nodes per hemisphere and `SPINAZIMUTHALPOINTS`
counts azimuths. For example, 16 and 16 give 514 directions including the
two poles. These settings are independent of the spatial PAW quadrature.

The physical spin densities, gradients and positive kinetic energy densities
are reconstructed before the local functional is evaluated. Quadrature
weights multiply the resulting energy and derivatives, not its inputs.
The isolated frozen-core SCAN XC energy is subtracted as a constant to
retain CP-PAW's valence-energy convention. The protocol reports both the
reconstructed energy and this reference. Skala's existing energy convention
is unchanged.

This path integrates the functional of the jointly reconstructed fields.
It does not evaluate separate smooth, all-electron one-center and pseudo
one-center XC energies. Those two PAW approximations need not coincide at
finite partial-wave completeness. The joint path includes nonlinear cross
terms through the reconstructed fields and differentiates the same discrete
energy through the smooth fields, on-site density matrices and quadrature
geometry. It uses only first functional derivatives, not the conventional
one-center XC Taylor expansion.

Native SCAN evaluates each rank's reconstructed point block locally. It does
not gather the complete atom block onto a group root for functional evaluation.
The nonlocal Skala model retains its complete-block evaluation and adjoint exchange.

The complete smooth, tau and one-center operators are mandatory. Native
SCAN rejects model/device settings and disabled operator contributions.

To thread native SCAN grid rows within an MPI rank, build with
`CPPAW_OPENMP=1 src/Buildtools/paw_build.sh -c fast_parallel -j8 -z` and
set `OMP_NUM_THREADS` to the cores assigned to each rank. The default build
does not require OpenMP. Grid rows are already distributed across MPI ranks.
With an NVIDIA compiler, leave this switch off if the Skala bridge or its
PyTorch dependency already loads GNU OpenMP.

Run the kernel, independent LibXC-reference and backend tests with

```sh
bash tests/unittests/scan/run.sh bin/Build_fast
python3 tests/unittests/scan/input_checks.py bin/fast/paw_fast.x
bash tests/unittests/skala_reconstruction/run.sh bin/Build_fast
```

The reconstruction suite includes independent pointwise kinetic-density
references for complex Bloch waves, packed real orbitals, nonuniform
occupations, analytic core orbitals and complex s/p/d PAW superpositions.
These checks test the fields themselves, not just energy derivatives.

The shared `tests/unittests/xc_spin/driver.mk` target `xc-spin-closed-test`
checks equal-spin adjoints and charge/spin directional derivatives through
the actual XC backend. It defaults to native SCAN. On a Skala-enabled build,
set `XC_FUNCTIONAL=SKALA XC_MODEL=/path/to/skala-1.1-rev1.fun` to run the
same checks with the neural model. These are backend consistency tests,
not self-consistent physical reference calculations.
`XC_DEVICE=CPU` remains the default. Set `XC_DEVICE=CUDA` with a compatible
CUDA model export to exercise the identical closed/open-shell checks on the
GPU. Native SCAN rejects a CUDA model-device selection.
The published Skala export uses mixed precision, so its finite differences
use steps above its Float32 rounding floor. CI also checks the separately
validated Float64 diagnostic export with smaller steps and a tighter bound.
Select it with `XC_MODEL_PRECISION=diagnostic64`; this test setting does not
change the production model or its arithmetic.
The companion `xc-spin-open-test` target checks unequal spin channels,
spin interchange of the energy and every adjoint, separate primitive
derivatives, and finite results when one spin channel is empty. It does
not replace self-consistent open-shell material or molecular references.

`tests/fulltests/scan_si2/run.py` audits an existing restart, while
`tests/fulltests/scan_si2/relax.py` requires explicit orbital-residual and
occupation-commutator convergence. The shared orbital, force and stress
verification drivers accept `--functional scan` without a model file.
Residual checks exclude occupation roundoff relative to the largest population
across both spins at the same k-point. An empty spin channel therefore cannot
normalize its own roundoff, while small k-point weights remain meaningful.
For basis and quadrature energy comparisons, `relax.py` accepts
`--functional scan` (the default) or `--functional skala --model MODEL`,
including collinear open-shell inputs. It also accepts `--electronic-only`.
It keeps the same stationarity tests while omitting
ionic forces. Its results explicitly distinguish energies from force validation.
Use `--charge-tolerance` to require agreement of the composite-grid electron
count with the independent PAW trace and occupation/core count. This check is
separate from electronic stationarity and does not certify energy convergence.
Warmup and the final stationarity window share one process in this mode,
so geometric quadrature caches do not need to be rebuilt between them.
Their finite-difference tests establish derivative consistency, not
independent physical accuracy. Joint reconstructed-density SCAN remains
under validation, particularly for quadrature and basis convergence and
comparison with independently converged calculations. Reference
comparisons must also account for the PAW dataset, frozen-core reference
and relativistic treatment. The retained
numerical second- and third-derivative kernel entry points are diagnostic
and are not used by this PAW path.
Native SCAN tests include saturated-spin limits. A density floor does not
create exchange in an otherwise empty spin channel. This avoids artificial
large kinetic-energy-density potentials in fully polarized calculations.

Start density-grid convergence checks at `CDUAL=4`, which is also the
default in the native SCAN verification drivers. `CHECK=T` reports low-density,
negative-tau and spin-channel von Weizsaecker-bound violations in the raw
reconstructed fields, including the quadrature-weighted electron count in
the affected region. These diagnostics can expose underresolved fields.
Increasing the atom-grid size alone does not refine the underlying density grid.
Check the density multipole cutoff `LRHOX` separately from the wavefunction
cutoff and both grids. Products of partial waves with maximum angular momentum
`lmax` require density multipoles through `2*lmax`. For example, the historical
Si2 PBE regression uses d projectors but truncates these multipoles at
`LRHOX=2`. Use `LRHOX=4` for a full-multipole Si2 accuracy comparison without
changing that regression input or its reference energy. A stationary restart
in a smaller basis or with truncated multipoles is not a convergence test for
the enlarged representation.
The native run and relaxation drivers also accept `--lebedev-orientations`.
This averages rotated copies of the selected angular rule. It increases the
point count without increasing the rule's formal polynomial exactness and
allows a separate check of angular aliasing in periodic fields.
Integrated Pauli and negative-tau deficits report the magnitude of the
violations in Hartree using absolute quadrature weights. They distinguish
rounding-level sign changes from finite deficits. Neither affected electron
counts nor integrated deficits are error bounds for the XC energy.
The native kernel retains the smooth SCAN continuation at negative iso-orbital
indicator alpha rather than imposing an extra alpha=0 clamp. Its boundary
references use LibXC with Fermi-hole-curvature (FHC) enforcement disabled.
LibXC's optional FHC enforcement changes gradient invariants and is a distinct
regularization. Match this convention in independent reference calculations.

## License

The CP-PAW code is distributed under the GNU Public License Version 3.
See the LICENSE file.
