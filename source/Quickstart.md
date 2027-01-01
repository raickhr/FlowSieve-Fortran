# First run: analytical winds

Run a full-sphere calculation without downloading reanalysis data. The test
generates a 256 × 128 velocity field from a spherical harmonic. You will
check the velocity reconstruction first, then test whether filtering at
1,500 km commutes with divergence and curl.

## 1. Build and prepare the runtime

Set `REPOSITORY_URL` to the clone URL of the repository or your fork.

```bash
git clone --recurse-submodules "$REPOSITORY_URL" FlowSieve_Fortran
cd FlowSieve_Fortran
```

Use Bash from the repository root. Choose the build instructions for
**one** system. The MPI launcher must match the compiler wrapper.

| System | Build and run |
| --- | --- |
| macOS | [Homebrew and Open MPI](Building-this-code.md#macos-with-homebrew) |
| Kumo at WHOI | [Intel oneAPI and Intel MPI](Building-this-code.md#kumo-at-whoi) |
| Other Intel MPI systems | [Choose a compatible template](Building-this-code.md#other-intel-mpi-systems) |
| Stellar AMD | [Compile on the login node](Building-this-code.md#stellar-amd-gcc-open-mpi), then [run in Slurm](Running.md#stellar-amd) instead of using the local commands below. |

For local runs, [prepare the test runtime](Running.md#prepare-the-runtime)
including `mpiNetCDF` and `ncdump`. The MPI Fortran program performs all
filtering. Python prepares fields, computes diagnostics and draws the maps.

## 2. Decompose and filter

```bash
test -x build/FlowSieve_Fortran/FlowSieve_Fortran
export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores MKL_NUM_THREADS=1
export MPI_NPROCS=4
make analytical-full-sphere-test
tests/Analytical/Production/run_scripts/run_filtering_test.sh --all
```

The Make target solves all four grid pairs. The filtering script
reuses the saved potentials on the two native grids (A → A and C → C).
For a larger Kumo test, set `MPI_NPROCS=18` and run
`NX=1024 NY=512 make analytical-full-sphere-test` before filtering.

## 3. Check the results

Start in `tests/Analytical/Production/AtoA/OUTPUT/` and repeat the checks
in `CtoC/OUTPUT/`. The two grids use different derivative stencils.

| Question | Where to look |
| --- | --- |
| Did the solver converge? | Check the PETSc convergence reason in `run.out`. |
| Does the reconstruction recover the input? | Compare the component RMS errors and the divergence-free and curl-free checks in `diangnostic.txt` (the filename uses this spelling). |
| Does the filter commute with differentiation? | Compare `components_percent` with `helmholtz_percent` in `filtering_*km.csv` for divergence and `curl_*km.csv` for curl. Smaller is better. |
| Where are the errors? | Inspect the signed residuals and latitude profiles under `plots/`. Check each map’s color scale. |

A close velocity fit does not imply a small commutation error.
[See the equations and measured errors](Scientific-report.rst) or
[run the ERA5 and GLORYS examples](Filtering-Examples.md).

## 4. Repeat only the step you need

With matching saved files, choose **one** command. These examples use
the A grid; use `--c-to-c` for the staggered grid.

```bash
runner=tests/Analytical/Production/run_scripts/run_filtering_test.sh
# New filter diameter, using the saved decomposition:
"$runner" --a-to-a --length 1000
# Recompute diagnostics from existing 1,500 km Fortran outputs:
"$runner" --a-to-a --length 1500 --diagnostics-only
# Redraw the saved 1,500 km comparison:
"$runner" --a-to-a --length 1500 --plots-only
```

Save a copy of the output directory before changing scales: a new Fortran
run can replace the previous filtered NetCDF files. See
[filtering saved results](Running.md#filtering-saved-production-results)
for the full set of inputs and outputs.
