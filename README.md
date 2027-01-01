# FlowSieve-Fortran

[Documentation](https://newcoarsegraining.readthedocs.io/en/latest/) ·
[Scientific report](https://newcoarsegraining.readthedocs.io/en/latest/stellar/FlowSieve-Stellar.html) ·
[Vector filtering](https://newcoarsegraining.readthedocs.io/en/latest/About-Coarse-Graining.html) ·
[Solver equations](https://newcoarsegraining.readthedocs.io/en/latest/About-this-code.html#helmholtz-solvers-and-differentiation-operators) ·
[Namelist reference](https://newcoarsegraining.readthedocs.io/en/latest/Configuration.html)

FlowSieve-Fortran is a modified Fortran implementation of the original
[FlowSieve](https://github.com/husseinaluie/FlowSieve) code by Benjamin A. Storer and Hussein Aluie.
The modifications include a PETSc-based Helmholtz solver and support for
collocated A grids and staggered C grids.
The original code is licensed under [OSL-3.0](https://github.com/husseinaluie/FlowSieve/blob/master/licence.md).

The code filters ocean currents and atmospheric winds on the
sphere. Its goal is **vector filtering that commutes with spatial
derivatives**: the divergence of a filtered velocity should equal the
filtered divergence, and the same should hold for vertical curl. For
example, filtering a divergence-free current should not create divergence.

## Why Helmholtz decomposition?

East and north point in different directions at different locations on a
sphere. Averaging the two velocity components as independent scalars
ignores this geometry and can introduce spurious divergence or curl.
Following [Aluie (2019)](https://doi.org/10.1007/s13137-019-0123-9),
FlowSieve-Fortran instead uses a **Helmholtz decomposition** to implement
the vector filter:

1. **Decompose** the horizontal velocity into a curl-free part described
   by a velocity potential φ and a divergence-free part described by a
   streamfunction ψ.
2. **Filter** φ and ψ with the same spherical scalar kernel at each
   requested length scale.
3. **Reconstruct** the filtered velocity from the two filtered potentials.
   Reuse the original potentials to explore other scales without solving again.

Commutation is exact in the continuous theory on the full sphere for a
fixed kernel that depends only on angular distance. On a numerical grid,
quadrature, discrete derivatives and boundaries can leave a residual.
The [ERA5 and GLORYS examples](https://newcoarsegraining.readthedocs.io/en/latest/Filtering-Examples.html) measure that
residual and compare it with filtering the two velocity components directly.

## Grids and solvers

FlowSieve-Fortran reads NetCDF fields on global and regional latitude–longitude
grids. The solver uses MPI and PETSc and supports four grid configurations:

| Input → output | Method |
| --- | --- |
| A → A | Keep both velocity components at cell centers and use conservative centered finite differences. |
| A → C | Interpolate velocities to cell faces, save the interpolated values, and use conservative finite volumes. |
| C → C | Use conservative finite volumes directly on the supplied face velocities, without interpolation. |
| C → A | Solve on the supplied faces, then average the reconstructed velocities to cell centers. |

C-grid output uses MOM6-style face axes: `nx+1` U locations and `ny+1` V
locations. The reader also accepts older files containing only the computational faces.

## Build and run

Clone with `--recurse-submodules` to include the build tools. Follow the
[build guide](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html)
for the compiler, MPI, NetCDF-Fortran and PETSc setup, then
[prepare the test environment](https://newcoarsegraining.readthedocs.io/en/latest/Running.html#prepare-the-runtime).

For a **build only**, run the command for your machine from the repository
root. Run `make clean` first when switching compilers or flags.

| Machine | Command | Build and test environment |
| --- | --- | --- |
| [Kumo](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#kumo-at-whoi) | `./build_in_kumo.sh` | [kumo-whoi-env.sh](config/kumo-whoi-env.sh) |
| [macOS](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#macos-with-homebrew) | `./build_in_macos.sh` | [macos-env.sh](config/macos-env.sh) |
| [Stellar AMD login node](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#stellar-amd-gcc-open-mpi) | `./build_in_stellar.sh` (clean build) | [stellar-amd-env.sh](config/stellar-amd-env.sh) |
| [Gaea C6](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#gaea-c6-intel-classic-cray-mpich) | `./build_in_gaea.sh` | [gaea-c6-env.sh](config/gaea-c6-env.sh) |

Export [installation overrides](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#choose-one-compiler-environment)
before building and running. No edits to the templates are needed.

On Gaea C6, [build PETSc](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html#build-petsc-on-gaea-c6)
with the same Cray modules before building FlowSieve-Fortran. Before the first
test job, run [the Miniforge setup](scripts/setup_gaea_conda.sh) on the
login node to install `mpiNetCDF`.

For example, on macOS with Homebrew, from the repository root:

```bash
git submodule update --init --recursive
source config/macos-env.sh
./build_in_macos.sh
make interpolation-test MKMF_TEMPLATE=config/mkmf/flowsieve-macos.mk
export MPI_NPROCS=4
make analytical-full-sphere-test
tests/Analytical/Production/run_scripts/run_filtering_test.sh --all
```

The first test generates a wind field and solves for its potentials.
The second filters at 1,500 km and compares divergence and curl on A and C
grids. Neither test needs external data.

For **all 16 production configurations**, build first, provide the
[four local NetCDF inputs](tests/README.md) and choose one runner:

```bash
./tests/run_all_tests_macos.sh    # 4 ranks
./tests/run_all_tests_kumo.sh     # 18 ranks
./tests/run_all_tests_gaea.sh     # Gaea C6 allocation, 64 tasks by default
./tests/run_all_tests_stellar.sh  # Stellar AMD allocation, 64 tasks by default
```

Each runner uses the existing executable for 16 Helmholtz configurations
and 40 Fortran filters at 1,500 km. See the [Gaea and Stellar guide](tests/HPC.md)
for batch submission, scratch staging and compact report verification.
On any HPC, run `./zip_outputs_hpc.sh` to
[transfer all case outputs](tests/HPC.md#transfer-full-outputs-from-any-hpc).
The run guide explains
[where to find the reports](https://newcoarsegraining.readthedocs.io/en/latest/Running.html#notebook-reports-and-local-files)
and [how to interpret the diagnostics](https://newcoarsegraining.readthedocs.io/en/latest/Running.html#interpret-the-diagnostics).

To **reuse existing decompositions**, run `make filtering-production-test`.
The Fortran executable filters the saved potentials with `filter_only.in`
and U, V, divergence and curl as scalars with `filter_components.in`.
See the [filtering tests](tests/README.md#run-a-case) for individual cases
and diameter overrides.

## Examples and results

- [Read the full HTML report](https://newcoarsegraining.readthedocs.io/en/latest/stellar/FlowSieve-Stellar.html):
  compare divergence and curl errors on A and C grids, inspect all 19
  Helmholtz reconstructions and review timings on four Stellar AMD nodes.
  [Report source and figures](reports/stellar-3088163/paper/).
- [ERA5 and GLORYS decompositions](https://newcoarsegraining.readthedocs.io/en/latest/Examples.html): velocity components,
  reconstruction errors and derivative checks.
- [Filtering ERA5 winds and GLORYS currents](https://newcoarsegraining.readthedocs.io/en/latest/Filtering-Examples.html):
  reproduce the 1,500 km comparison and read the divergence and curl maps.
- [Four-node Stellar results](reports/stellar-3088163/README.md):
  reconstruction and commutation errors for all five datasets, with CSVs.

## Scientific references

- **Spherical vector filter:** Hussein Aluie (2019).
  [Convolutions on the sphere: commutation with differential operators](https://doi.org/10.1007/s13137-019-0123-9).
  *GEM – International Journal on Geomathematics*, **10**, 9.
  [Open manuscript, §§6–7](https://arxiv.org/abs/1808.03323).
- **Original FlowSieve software:** Benjamin A. Storer and Hussein Aluie (2023).
  [FlowSieve: A Coarse-Graining Utility for Geophysical Flows on the Sphere](https://doi.org/10.21105/joss.04277).
  *Journal of Open Source Software*, **8**(84), 4277.
