# Build FlowSieve-Fortran

The build creates one MPI executable. The grid, variables, solver and
interpolation orders are runtime choices: changing the
[namelist](Configuration.md) does not require recompilation.

## 1. Get the source and build tools

Set `REPOSITORY_URL` to the clone URL of the repository or your fork.

```bash
git clone --recurse-submodules "$REPOSITORY_URL" FlowSieve-Fortran
cd FlowSieve-Fortran
```

For an existing checkout missing `tools/mkmf/bin/mkmf`, run
`git submodule update --init --recursive` from the repository root. All
commands below start there and use Bash.

| Dependency | What to check |
| --- | --- |
| Git, GNU Make, Perl and a POSIX shell | The pinned GFDL `mkmf` submodule generates the Fortran dependency rules. |
| Fortran compiler and MPI | Use an MPI Fortran wrapper for both compilation and linking. The launcher must use the same MPI installation. |
| NetCDF-Fortran | Use `nf-config --fflags` and `nf-config --flibs` or the Cray wrapper on Gaea C6. NetCDF-C alone is insufficient. |
| PETSc | Use a real, double-precision, Fortran-enabled build compatible with the compiler and MPI. Most templates expect `include/` and `lib/` under `PETSC_DIR`. |
| Production tests only | Bash, Conda, `ncdump` and the packages in `tests/requirements.txt` (including Jupyter notebook execution). The MPI executable itself does not require Python. |

## 2. Choose one compiler environment

Each platform's build and production test scripts source the same environment
file in `config/`. For manual commands, source that file in Bash first.
The paths below are examples or defaults, not required installation locations.
Export overrides before building and keep them set when running or submitting jobs.

| Variable | What to set |
| --- | --- |
| `PETSC_DIR` | Prefix of the PETSc installation matching your compiler and MPI. |
| `NF_CONFIG` | Path to the matching NetCDF-Fortran `nf-config`. On Gaea leave unset to use `ftn`. |
| `KUMO_NETCDF_DIR`, `KUMO_INIT_SCRIPT` | Kumo NetCDF prefix and optional Intel setup script. |
| `HOMEBREW_PREFIX`, `NC_CONFIG`, `HDF5_MPI_DIR` | macOS Homebrew prefix, NetCDF-C configuration tool and MPI HDF5 prefix. |
| `CONDA_INIT_SCRIPT`, `CONDA_ENV` | Optional Bash initialization script and test environment name (default `mpiNetCDF`). |

### Kumo at WHOI

Use a shell without Conda MPI on its search paths. `./build_in_kumo.sh`
defaults to `$HOME/myLibraries/petsc` and `$HOME/myLibraries/netcdf_intel`.
It sources `setEnvVars.sh` from the NetCDF prefix if present. For another
setup, export `KUMO_INIT_SCRIPT` or preload the Intel environment. The
following manual commands check the selected tools before compiling:

```bash
source config/kumo-whoi-env.sh
command -v ifx mpiifx mpirun
"$NF_CONFIG" --version
"$NF_CONFIG" --fflags
"$NF_CONFIG" --flibs
ls "$PETSC_DIR/include/petsc" "$PETSC_DIR"/lib/libpetsc.*
make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
```

The template sets `FC=mpiifx` and `LD=mpiifx`. This is the Intel MPI
wrapper for `ifx`. It uses `-O3 -xCORE-AVX512 -fp-model=precise` on
Kumo's Intel Core i9-10980XE. Do not assume that binary will run on other
processors. For a different Intel CPU, use an appropriate architecture flag
or pass `INTEL_ARCH_FLAGS=` to omit the Kumo-specific flag.

If oneAPI says `setvars.sh has already been run`, check the wrapper paths and
`nf-config` output above. The message means initialization was skipped, not
that the build failed. A fresh shell is preferable to repeatedly forcing
initialization.

### Stellar AMD (GCC / Open MPI)

On the **stellar-amd login node**, run `./build_in_stellar.sh`.
It sources `config/stellar-amd-env.sh` (also used by the test runner),
cleans the production build and uses `config/mkmf/flowsieve-stellar-amd.mk`
with `mpif90` and `-O2`. The default PETSc prefix is
`$HOME/software/petsc_amd_openmpi`. To check an alternative installation:

```bash
export PETSC_DIR=/path/to/your/petsc
source config/stellar-amd-env.sh
command -v mpif90
"$NF_CONFIG" --version
```

Run [the production suite](Running.md#stellar-amd) separately inside Slurm.

### Gaea C6 (Intel Classic / Cray MPICH)

Start in a fresh C6 Bash login shell outside Conda. These versions come
from the C6 branch of [SHiELD's Intel environment](https://github.com/NOAA-GFDL/SHiELD_build/blob/main/site/environment.intel.sh).
Use the Cray wrapper `ftn` for both compilation and linking, not `mpiifx`.
The template uses `-O3` with `-fp-model source` and leaves default real sizes
alone because FlowSieve-Fortran sets its own kinds.

#### Build PETSc on Gaea C6

Skip this step if you already have a compatible real, double-precision
PETSc with Fortran bindings. Otherwise, start at the FlowSieve-Fortran repository
root. Use the same module setup as `build_in_gaea.sh` and the Gaea test
runner, including the Genoa CPU target, Intel Classic, Cray MPICH, HDF5,
NetCDF and huge pages. The Cray wrappers are `cc`, `CC` and `ftn`.

```bash
source config/gaea-c6-env.sh
module list
command -v cc CC ftn
ftn --version
```

Use a PETSc source tree **separate from the installation prefix**. If you
already have the sources, skip the clone and adjust `petsc_src`. The
subshell clears FlowSieve-Fortran's PETSc settings during configuration and
returns you to the FlowSieve-Fortran directory after installation.

```bash
petsc_src="$HOME/src/petsc"
mkdir -p "$HOME/src" "$HOME/mylibs"
git clone --branch release --depth 1 https://gitlab.com/petsc/petsc.git "$petsc_src"

(
    set -e
    cd "$petsc_src"
    unset PETSC_DIR PETSC_ARCH
    ./configure \
        --prefix=${HOME}/mylibs/petsc \
        --with-cc=cc \
        --with-cxx=CC \
        --with-fc=ftn \
        --with-debugging=0 \
        --with-shared-libraries=1
    make -j4 all
    make install
)
```

The shared setup unloads `cray-libsci`. If configure cannot find BLAS/LAPACK
and you want to use LibSci, remove `module unload cray-libsci` from
`config/gaea-c6-env.sh`, load `cray-libsci` there and repeat the setup and
build so PETSc, FlowSieve-Fortran and the tests all use the same libraries.
See the [PETSc installation guide](https://petsc.org/release/install/install/)
for other BLAS/LAPACK options.

(build-flowsieve-on-gaea-c6)=
#### Build FlowSieve-Fortran on Gaea C6

After a successful installation, point `PETSC_DIR` at the **installed**
prefix, not the source tree. For an existing installation, substitute its
prefix below.

```bash
export PETSC_DIR="$HOME/mylibs/petsc"
unset PETSC_ARCH
ls "$PETSC_DIR/include/petsc/finclude/petscksp.h" "$PETSC_DIR"/lib/libpetsc.so*
make clean
./build_in_gaea.sh
```

For an in-tree build, set `PETSC_DIR` to the PETSc source root and
`PETSC_ARCH` to its configuration subdirectory instead. If a site PETSc
module supplies **both** headers and libraries through `ftn`, load it and
run `export PETSC_DIR=""` to suppress the default prefix.
Use `module spider petsc` to check availability.
For static PETSc, set `PETSC_LIBS` to the full link line including dependencies.

For a manual build and interpolation check instead, load the same modules
in your current shell. The build script's environment does not persist.

```bash
source config/gaea-c6-env.sh
unset NF_CONFIG  # ftn uses the loaded cray-netcdf module
export MKMF_TEMPLATE=config/mkmf/flowsieve-gaea-c6.mk
make clean
make -j4
make interpolation-test
```

If `ftn` cannot find `netcdf.mod` or the NetCDF Fortran library, set
`NF_CONFIG` to the matching installation's absolute `nf-config` path and
rebuild. Use `srun` for MPI launches inside a C6 Slurm allocation.

### Other Intel MPI systems

The default template is `config/mkmf/flowsieve-intel.mk` outside macOS and
`config/mkmf/flowsieve-macos.mk` on macOS. Load the site's
Fortran, MPI, HDF5, NetCDF and PETSc environment first. For example, an
Intel setup can use the following modules; check the
available versions with `module spider` on your system.

```bash
module load intel-oneapi/2024.2 intel-mkl/2024.2 intel-mpi/oneapi/2021.13
module load fftw/oneapi-2024.2/intel-mpi/3.3.10
module load hdf5/oneapi-2024.2/intel-mpi/1.14.4
module load netcdf/oneapi-2024.2/hdf5-1.14.4/intel-mpi/4.9.2
```

Set the PETSc prefix and the path to the compatible **Fortran** configuration
tool. For example:

```bash
export PETSC_DIR="$HOME/software/petsc_intel_oneapi"
export NF_CONFIG="$(command -v nf-config)"
command -v mpiifx mpirun
"$NF_CONFIG" --flibs
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-intel.mk FC=mpiifx LD=mpiifx
```

If a site provides the classic Intel compiler and matching libraries instead,
override both commands with `FC=mpiifort LD=mpiifort`. Avoid selecting
`nf-config` from a Python environment built with a different Fortran compiler.

### macOS with Homebrew

The GNU Fortran/Open MPI setup uses `brew --prefix` on both Intel and
Apple Silicon Macs. If `brew` is not on `PATH`, export `HOMEBREW_PREFIX`
before sourcing the environment. To check the same toolchain manually:

```bash
source config/macos-env.sh
command -v mpifort nf-config nc-config
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
make interpolation-test MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
```

The macOS template and standalone test add the Homebrew `hdf5-mpi/lib`
directory when present so the linker can find PETSc's HDF5 Fortran helper
libraries. Set `HDF5_MPI_DIR` to override the MPI HDF5 installation.
For other prefixes, put the matching MPI wrappers on `PATH`, set
`MPIEXEC_PATH` to that installation's `mpirun`, and pass the installed
locations explicitly:

```bash
make -j4 MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk \
  HOMEBREW_PREFIX="$(brew --prefix)" \
  PETSC_DIR="$(brew --prefix petsc)" \
  NF_CONFIG="$(brew --prefix netcdf-fortran)/bin/nf-config" \
  NC_CONFIG="$(brew --prefix netcdf)/bin/nc-config"
```

## 3. Check the build

Verify the executable exists, then run the interpolation check if you
have not already done so. The template below is the **Kumo** example:

```bash
test -x build/FlowSieve_Fortran/FlowSieve_Fortran
make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk
```

Use the same template and dependency overrides as the preceding build.
The interpolation check is a small, single-process test. It checks midpoint
weights, the periodic seam, boundaries, masked stencils, staggered potentials
and gauge constraints. Expect `Helmholtz interpolation tests passed`.
To enable Intel array bounds checks for this test only:

```bash
make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk \
  FFLAGS="-O0 -g -check bounds -fpe0 -traceback"
```

For an MPI end-to-end check, [prepare the runtime](Running.md#prepare-the-runtime)
and run `MPI_NPROCS=4 make analytical-full-sphere-test`. This uses the
production executable with generated data, not the standalone program.
To include ERA5, GLORYS, ROMS and MOM6, follow the
[four-rank production workflow](Running.md#run-all-production-cases-with-four-mpi-ranks).
The Make option `-j4` controls build jobs, not MPI ranks.

## Build directories and rebuilding

`make` calls `scripts/generate_makefile.sh` to scan `src/` with `list_paths`
and generate `path_names` and a dependency-aware `Makefile`, then invokes
Make in `build/FlowSieve_Fortran/`. Edit the template or pass Make variables,
not the generated rules.

- `make configure` generates the build files without compiling. Pass the
  same `MKMF_TEMPLATE` used for the build.
- `make clean` removes the generated rules, objects, modules and production
  executable from the selected `MKMF_BUILD_DIR`. Rebuild after changing
  compilers, MPI stacks or flags; an existing object may otherwise be reused.
- `MKMF` and `LIST_PATHS` override the bundled tools. `CPPDEFS` supplies
  preprocessor definitions, not runtime settings.

For an isolated build, set **both** directory variables to the same absolute
path. The generator uses `BUILD_DIR` and the top-level Makefile uses
`MKMF_BUILD_DIR`.

```bash
out="$PWD/build/tests/kumo-check"
make -j6 MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk \
  BUILD_DIR="$out" MKMF_BUILD_DIR="$out"
export FLOWSEIVE_EXE="$out/FlowSieve_Fortran"
```

The launcher variable really is spelled `FLOWSEIVE_EXE`. Unset it to switch
back to the default executable.

## Troubleshooting

| Symptom | Check |
| --- | --- |
| `mkmf was not found` or missing `list_paths` | Initialize the submodule and check that the two scripts under `tools/mkmf/bin/` are executable. |
| `mpiifx: command not found` | Load both Intel Fortran and Intel MPI, then check `command -v mpiifx`. |
| Missing `netcdf.mod` or a module-version error | Inspect `"$NF_CONFIG" --fflags` and the compiler used to build NetCDF-Fortran. |
| Missing PETSc modules or `-lpetsc` | Check `PETSC_DIR`, Fortran bindings and library search paths. |
| Launch failures or conflicting MPI libraries | Outside Conda, check `command -v mpirun`. On Linux inspect `ldd build/FlowSieve_Fortran/FlowSieve_Fortran` for the MPI, PETSc and NetCDF libraries and unresolved dependencies. |

## Build the documentation

Use a separate Python environment for the documentation packages in the
repository-root `requirements.txt`. The following builds the Sphinx site
without writing into the production build or the report source.

```bash
python -m pip install -r requirements.txt
make -C source html BUILDDIR=../build/tests/docs SPHINXOPTS="-W --keep-going"
```

Open `build/tests/docs/html/index.html`. The HTML build also publishes
the [scientific report](Scientific-report.rst) under `stellar/`, copying
the manuscript and its maps from `reports/stellar-3088163/paper/`.
It does not need TeX, MPI or the simulation inputs. Read the Docs uses
the same `source/conf.py` and requirements file.
