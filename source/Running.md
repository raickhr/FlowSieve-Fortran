# Run FlowSieve-Fortran

Start at the repository root after [building the executable](Building-this-code.md).
The analytical case generates its own input. ERA5, GLORYS, ROMS and MOM6 need local
NetCDF files. The launchers do not compile the solver.

## Prepare the runtime

Use Bash and the same MPI installation as the [build](Building-this-code.md).
For individual cases, run `source config/kumo-whoi-env.sh` on Kumo or
`source config/macos-env.sh` on macOS. The full suite runners do this
automatically. The Gaea and Stellar
suite runners use `srun`. On other systems, set
`export MPIEXEC_PATH="$(command -v mpirun)"` **before** activating Conda.

The launchers use Conda for input preparation, plotting and notebooks.
**Gaea C6:** run `./scripts/setup_gaea_conda.sh` once on the login node
instead of the commands below. It loads `miniforge3`, installs the
`mpiNetCDF` environment from conda-forge and verifies the test dependencies.
The Gaea runner loads `miniforge3` again in the job. To use Conda manually
in a fresh Gaea shell, run `module load miniforge3`.

**Other platforms:** with `conda` on your path, create the environment once (skip the first
command if it already exists), then install and check the test dependencies:

```bash
conda create -n mpiNetCDF -c conda-forge python pip libnetcdf
conda run -n mpiNetCDF python -m pip install -r tests/requirements.txt
conda run -n mpiNetCDF python -c 'import numpy, netCDF4, matplotlib, cmocean, nbconvert, ipykernel'
conda run -n mpiNetCDF bash -c 'command -v ncdump'
```

All production cases need `ncdump`. The root `requirements.txt` is only
for building documentation. To select a specific Conda installation, export
`CONDA_INIT_SCRIPT` with the absolute path of its `etc/profile.d/conda.sh`
or your site setup script. The shared `config/conda-runtime.sh` otherwise
uses `$HOME/runConda.sh` if present, then falls back to Conda's Bash hook.
The Gaea runner defaults to Miniforge's initialization script.

The production launchers deactivate Conda **twice** before MPI (the test
environment and its base layer). The Helmholtz runner reactivates it for
diagnostics. The filtering driver uses the environment's absolute Python
path after deactivation, keeping Conda MPI out of the Fortran runs.
To pin the launcher before Conda
modifies the path and use one thread per rank on Kumo:

```bash
export MPIEXEC_PATH="$(command -v mpirun)"
export OMP_NUM_THREADS=1 OMP_PROC_BIND=close OMP_PLACES=cores
export MKL_NUM_THREADS=1 MKL_DYNAMIC=FALSE
export I_MPI_PIN=1 I_MPI_PIN_DOMAIN=core
export PETSC_OPTIONS="-ksp_converged_reason"
```

Check that `MPIEXEC_PATH` points to Intel MPI, not Conda. Kumo has 18
physical cores and 36 hardware threads. On a cluster, choose the rank count
to fit the allocation.

(stellar-run)=
## Stellar AMD

From the repository root on shared scratch, build on the stellar-amd login
node with `./build_in_stellar.sh`. Then choose **one**:

```bash
sbatch -A YOUR_ACCOUNT tests/run_all_tests_stellar.sh
# OR, inside an existing AMD allocation:
./tests/run_all_tests_stellar.sh
```

The runner uses `srun`, one CPU per rank, and the precompiled executable.
It uses the Conda setup above and defaults to `mpiNetCDF`. The
[scientific report](Scientific-report.rst) gives the four-node timings,
commutation errors and reconstruction maps for the archived run.

## Gaea C6 and Stellar reports

On Gaea C6 run `./tests/run_all_tests_gaea.sh` inside an allocation, or
submit it with `sbatch --cluster c6 --ntasks=64` and your account and resource options. Both Slurm
runners print a compact ZIP path. Set `FLOWSIEVE_SCRATCH` to a shared
scratch directory and use `scripts/submit_hpc.sh` with
`gaea` or `stellar` to stage a separate scratch copy before submission.
See the {download}`HPC guide (Markdown) <../tests/HPC.md>`
for examples and offline report checks.

## Run all production cases with four MPI ranks

Start in the repository root. Supply the four local inputs below; Git
does not include the NetCDF data. The launchers create all derived inputs.

| Case | Required input | Modes in execution order |
| --- | --- | --- |
| Analytical production | Generated automatically | A → A, A → C, C → A, C → C |
| ERA5 | `tests/ERA5_test/INPUT/ERA5_test.nc` | A → A, A → C, C → C |
| GLORYS | `tests/GLORYS_test/INPUT/GLORYS_test.nc` | A → A, A → C, C → C |
| ROMS | `tests/ROMS_test/INPUT/ROMS_test.nc` | A → A, A → C, C → C |
| MOM6 | `tests/MOM6_test/INPUT/MOM6_ocean_out_test.nc` | C → C, C → A, A → A |

This runs **16 decomposition configurations and 40 Fortran filter launches
(12 divergence and 12 curl comparisons)** sequentially with four ranks and one
thread per rank. The subshell stops on the first failed case. Do not use
`make test` for this workflow: it includes the single-process standalone
reference and omits the four external datasets.

```bash
(
  set -e
  export MPI_NPROCS=4 OMP_NUM_THREADS=1
  export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
  make production-test
)
```

For output checks and combined CSVs, choose the runner for your build.
None of these scripts recompiles FlowSieve-Fortran.

| Command | MPI ranks |
| --- | --- |
| `./tests/run_all_tests_macos.sh` | 4 |
| `./tests/run_all_tests_kumo.sh` | 18 |
| `./tests/run_all_tests_gaea.sh` | `SLURM_NTASKS` (64 by default) |
| `./tests/run_all_tests_stellar.sh` | `SLURM_NTASKS` (64 by default) |

Under Slurm, choose ranks with `--ntasks` and optionally specify `--nodes`.
Outside Slurm, override the default with `MPI_NPROCS`, for example
`MPI_NPROCS=8 ./tests/run_all_tests_macos.sh`.

Do not wrap the scripts in `mpirun`: the [shared launcher](#launcher-variables)
starts MPI itself. Check for `ranks=4, threads=1` in the terminal.
Each mode reads its own `flowsieve.in` and replaces its prior results
in `OUTPUT/`. Inspect `run.out` for PETSc iterations and `Ending program`,
`diangnostic.txt` for the numerical checks, and `plots/` for the figures.
The filename `diangnostic.txt` is the literal spelling used by the scripts.
Each ROMS run solves two velocity pairs, so the complete suite runs **19
linear solves**. See [Interpret the diagnostics](#interpret-the-diagnostics).

To rerun just one mode, replace `--all` with its flag. For example:

```bash
MPI_NPROCS=4 tests/ROMS_test/run_scripts/run_helmholtz_decomp_test.sh --a-to-c
MPI_NPROCS=4 tests/ROMS_test/run_scripts/run_helmholtz_decomp_test.sh --c-to-c
```

ERA5, GLORYS and ROMS C → C require the corresponding A → C output. Rerun
A → C first after changing its input or interpolation settings.
MOM6 C → C reads native faces and has no such dependency.

## Filtering saved production results

For commands, maps and measured errors on both grids, see the
[ERA5 and GLORYS filtering examples](Filtering-Examples.md).

Each production case has two scripts in `run_scripts/`. Run
`run_helmholtz_decomp_test.sh --all` once to prepare all inputs and
potentials. To filter existing solves, run only the second script:

```bash
MPI_NPROCS=4 tests/ERA5_test/run_scripts/run_filtering_test.sh --all
tests/ROMS_test/run_scripts/run_filtering_test.sh --c-to-c --length 1500
tests/GLORYS_test/run_scripts/run_filtering_test.sh --a-to-a --plots-only
```

Use `make filtering-production-test` to filter all five cases without
rerunning the solvers. ROMS includes barotropic and sigma velocities.

| Option | What it does | What must already exist |
| --- | --- | --- |
| `--all` | Filter both native grids at 1,500 km by default. | Prepared inputs and matching A → A and C → C potentials. |
| `--a-to-a` or `--c-to-c` | Select a single native grid. | Inputs for that grid only. |
| `--length 1000` | Override the filter diameter in km for one run. | Saved potentials; no new solve is needed. |
| `--diagnostics-only` | Recompute derivatives, errors and maps without MPI. | Matching filtered potentials and scalar outputs at the requested diameter. |
| `--plots-only` | Redraw the maps without recomputing errors. | Saved comparison NetCDF files. |

**Keep a copy before changing the diameter.** A new filtering run can
replace the previous Fortran outputs. A CSV or PNG alone is not enough
to rerun the diagnostics.

### What runs in Fortran?

All filtering uses the MPI Fortran executable. The driver stages U, V,
divergence and vertical curl as scalars using a separate `filter_components.in`.
They share a grid on A; on C they run separately on the two face grids
and the center (divergence) and corner (curl) grids with the same transition width. The `filter_only.in`
pass reads saved potentials and reconstructs velocity. Python computes
both derivatives, scores the results and draws the maps.

### Which points count towards the error?

The **filter** uses zero-extended ocean velocities before differentiation,
retaining the interpolated GLORYS coastal faces. Do not mask the derivatives
or solved potentials again. Filtered fields can extend onto land.

The **diagnostics** give excluded cells zero weight and show them in gray:

- Global scores use safe rows within ±75° latitude.
- ROMS, MOM6 and GLORYS require a wet center and its four wet neighbors
  for center scores, or four surrounding wet centers for corner scores.
- Open regional edges have a buffer of one kernel support radius plus two cells.

See each grid's `OUTPUT/plots/` for maps. The parent `OUTPUT/` contains the MPI log
`run_filt_only_test.out`, effective scalar namelists (`components*.in`),
staged scalar inputs, Fortran outputs (`*_filt_time001.nc`) and
`filtering_*km.nc` (divergence) and `curl_*km.nc` (curl) with matching CSVs. Use
`--diagnostics-only` to reuse both sets of matching Fortran outputs
or `--plots-only` to redraw a stored comparison.

## Analytical test: generated full-sphere winds

```bash
MPI_NPROCS=4 make analytical-full-sphere-test
# Equivalent direct launch, or select one mode with --a-to-a, --a-to-c, --c-to-a or --c-to-c.
case_dir=tests/Analytical/Production
MPI_NPROCS=4 "$case_dir/run_scripts/run_helmholtz_decomp_test.sh" --all
```

The Make target runs all four modes by default. The script without flags
defaults to A → A, like ERA5, GLORYS and ROMS. For compatibility, setting
`GRID_TYPE=A` or `GRID_TYPE=C` selects just the corresponding native run
when no explicit flag is given. The generator writes each input under
`INPUT/<mode>/analytical_test.nc`. Each mode has its own `flowsieve.in`,
`OUTPUT/run.out`, `OUTPUT/diangnostic.txt` and `OUTPUT/plots/`.
No external data or prior run is needed.

The defaults are `NX=256`, `NY=128`, spherical harmonic order `M=3`, degree
`N=5` and peak component speed 2 m/s. The potentials have cosine and sine
longitude phases. These tests use discrete derivatives of known potentials,
not a pointwise continuum solution.

- **A → A:** collocated centered differences, with the solver's reflected
  end conditions on the first and last fitted latitude rows.
- **A → C:** the same A-grid fixture, interpolated by the solver. For order
  two, the checker independently verifies the face averages, including the
  periodic seam. It measures reconstruction against the saved face targets.
- **C → A:** solve the native face fixture and compare the centered output
  against independently averaged input faces, including the periodic seam.
- **C → C:** generate the harmonic directly on staggered faces, independently
  of A → C. Check that the solver did not change the input velocities.

Both native runs also compare each component with the manufactured
`exact_*` fields. Interpolating the A-grid components individually need not
preserve their C-grid divergence or curl, so that comparison is not made for
A → C. The solver uses CG + GMG with `rel_tol=1d-12`; the separate Python
regression limit is `1e-6` for relative reconstruction and for the maximum
native component error divided by peak input speed.

Each mode writes the diagnostic table to `OUTPUT/diangnostic.txt` and
the reconstruction and derivative figures to `OUTPUT/plots/`.

For the larger case on Kumo:

```bash
MPI_NPROCS=18 NX=1024 NY=512 make analytical-full-sphere-test
```

### Native A-grid regression without ERA5 data

The small manufactured fixture uses centered derivatives of smooth potentials.
It checks the four velocity components separately against a known discrete
split, rather than testing only their sum. It is not a continuum accuracy
test. From the project root with the Intel environment loaded:

```bash
case_dir=$(mktemp -d)
era="$PWD/tests/ERA5_test"
fixture="$era/python_scripts_for_diagnostics_input_preparation_and_plotting/test_native_a.py"
(
  source config/conda-runtime.sh
  conda activate "${CONDA_ENV:-mpiNetCDF}"
  python "$fixture" generate "$case_dir/INPUT/ERA5_test.nc"
)
TEST_DIR="$case_dir" MPI_NPROCS=4 "$era/run_scripts/run_helmholtz_decomp_test.sh"
(
  source config/conda-runtime.sh
  conda activate "${CONDA_ENV:-mpiNetCDF}"
  python "$fixture" verify "$case_dir/AtoA/OUTPUT/ERA5_test_phi_psi_time001.nc"
)
```

### Other test targets

| Command | What runs |
| --- | --- |
| `make interpolation-test MKMF_TEMPLATE=config/mkmf/kumo-whoi-intel.mk` | Compiles and runs the interpolation checks without a NetCDF fixture or MPI launch. |
| `make cgrid-test` | Generates a fixture and compiles a separate single-process PETSc CG/GAMG reference program. It uses `PETSC_COMM_SELF`, not the distributed solver. |
| `MPI_NPROCS=4 make filtering-test` | Runs [direct spherical filtering checks](About-Coarse-Graining.md#check-the-filter) with generated inputs and writes impulse and divergence plots. |
| `MPI_NPROCS=4 make filtering-saved-test` | Compares the two divergence paths using existing analytical and ERA5 AtoA and CtoC solves. Use `CASES=glorys LENGTH_KM=100` for GLORYS. |
| `make test` | Runs interpolation, standalone, analytical production and filtering tests. It does not build the production executable or run ERA5, GLORYS, ROMS or MOM6. |

The standalone launcher reads `tests/Analytical/Standalone/flowsieve.in` for
fixture parameters and builds the separate Fortran program under `source_code/`.
It does not switch Conda environments. Supply a compatible
Python interpreter and compiler/library stack in the launching shell. Set
`FC=mpiifx`, `NF_CONFIG`, `PETSC_DIR` (or `PETSC_PREFIX`) and `NETCDF_PREFIX`
to override its defaults. Outside macOS, supply a PETSc prefix and put
the MPI and NetCDF tools on `PATH`. Running multiple copies of this test does
not distribute its matrix.

## ERA5, GLORYS and ROMS: run and compare the three modes

The three datasets stay in separate case directories. After placing each
NetCDF file in its own `INPUT/` (see below), use the same command-line
options for each case:

```bash
era=tests/ERA5_test
glorys=tests/GLORYS_test
roms=tests/ROMS_test
MPI_NPROCS=4 "$era/run_scripts/run_helmholtz_decomp_test.sh" --all
MPI_NPROCS=4 "$glorys/run_scripts/run_helmholtz_decomp_test.sh" --all
MPI_NPROCS=4 "$roms/run_scripts/run_helmholtz_decomp_test.sh" --all
```

| Option | Run directory | Velocity reference and diagnostic operator |
| --- | --- | --- |
| `--a-to-a` (default) | `AtoA/` | Original centers; conservative symmetric FD. |
| `--a-to-c` | `AtoC/` | Saved interpolated faces; conservative flux and circulation. |
| `--c-to-c` | `CtoC/` | Saved faces read directly as C input; same C operators, no interpolation. |
| `--all` | All three, in order | Run each solve and its checks independently. |

Each launcher reads the selected mode's namelist without overwriting it.
Edit that file to change solver or fill settings. For example:

```text
ERA5_test/
  INPUT/ERA5_test.nc
  INPUT/CtoC/ERA5_test.nc        # generated from AtoC
  run_scripts/run_helmholtz_decomp_test.sh
  run_scripts/run_filtering_test.sh
  python_scripts_for_diagnostics_input_preparation_and_plotting/
  AtoA/                          # same layout in AtoC and CtoC
    flowsieve.in
    filter_only.in              # native AtoA and CtoC
    OUTPUT/
      run_filt_only_test.out
      run.out
      diangnostic.txt
      ERA5_test_phi_psi_time001.nc
      plots/
```

The two A-input modes use the same centered velocities. A → C adds
`_c` before `_time001.nc` and saves the interpolated `input_*` fields
alongside the decomposition. Run it before `--c-to-c`: all three
fixtures start on A grids, so the launcher extracts those first-record
face fields, coordinates and mask into a C-grid input under `INPUT/CtoC/`.
It does **not** use the sum of the decomposed components. This tests C-grid
readback, not a second independent observation. The diagnostic verifies
that the C → C solver preserves the input face values.

For ROMS, this equality applies to **wet faces**, not the filled land
extension. A → C fills land at centers before averaging onto faces, then
masks coastal faces on disk. C → C fills the missing faces directly. The
two components can therefore differ even when their sums agree on wet
faces. Compare each reconstruction to its input, not to the other split.

All three cases report the same area-weighted metrics in `OUTPUT/diangnostic.txt`.
Compare the RMS velocity errors (m/s), divergence of the divergence-free
component and curl of the curl-free component (s⁻¹). ERA5 has one wind pair.
ROMS prefixes figure names with `barotropic` or `sigma`. Each pair gets a 2 × 3 velocity figure (input,
reconstruction, error), a 2 × 2 component figure (divergence-free and
curl-free velocities) and a 2 × 2 derivative figure (input divergence and
curl alongside the corresponding residuals). See [Reading the figures](#reading-the-figures).

## MOM6 test: native regional C-grid currents

Place the single-record file `MOM6_ocean_out_test.nc` in
`tests/MOM6_test/INPUT/`. The full test suite expects
`SSU(time, yh, xq)` and `SSV(time, yq, xh)` in NetCDF file order, with
one-dimensional coordinate variables and **one more** face than center
along each staggered axis. The reference file has 4608 × 3072 centers,
4609 U columns and 3073 V rows.

```bash
MPI_NPROCS=4 tests/MOM6_test/run_scripts/run_helmholtz_decomp_test.sh
```

The default is C → C. Use `--c-to-a` to solve on native faces and output
centers, `--a-to-a` to average the input into `INPUT/AtoA/` **before**
solving at centers, or `--all` to run all three. The Python preparation
and C → A reference use the full face axes. For native C input the
Fortran reader accepts MOM6's
exterior faces (`xh+1`, `yh+1`) or compact regional axes (`xh-1`, `yh-1`).
It reads only the computational faces and infers a center wet mask from
valid faces if `wet_mask` is absent. All C output uses the full MOM6 axes;
unsolved regional exterior faces are masked.

The C → C checker compares the saved face locations, masks and wet velocities
against the original record. Find the decomposition and diagnostics
under `CtoC/OUTPUT/` and maps under `CtoC/OUTPUT/plots/`. The full
4608 × 3072 case has about 28 million unknowns; allow for the PETSc matrices
and replicated grid storage when selecting ranks.

## ERA5 test: global 10 m winds

The NetCDF input is not shipped with the repository. In
`tests/ERA5_test/` the launcher expects:

- `INPUT/ERA5_test.nc` with `u10` and `v10` on the same grid, in
  `(valid_time, latitude, longitude)` order. The reference grid is
  1440 × 721 at 0.25°, longitude 0 to 359.75° without a repeated seam,
  latitude 90° to −90°. No temperature field is needed.
- `AtoA/flowsieve.in` selecting these winds, `grid_type='A'`,
  `domain_type='global'` and `coordinate_units='degrees'`.
- A time coordinate with `units` and `calendar`, and wind variables with
  `units` and `long_name`. See `INPUT/ERA5_test.ncdump.txt` for an example.

```bash
era=tests/ERA5_test
mkdir -p "$era/INPUT"
# Place ERA5_test.nc in that directory before launching.
set -o pipefail
MPI_NPROCS=4 "$era/run_scripts/run_helmholtz_decomp_test.sh"
```

The [namelist](Configuration.md) selects unregularized CG with geometric
multigrid (`solver_type='mg'`) and `rel_tol=1d-12`. The default run writes
`AtoA/OUTPUT/ERA5_test_phi_psi_time001.nc`. A → C writes
`AtoC/OUTPUT/ERA5_test_phi_psi_c_time001.nc` with `input_u10` and
`input_v10` and both components on the same faces.

The diagnostic reads the output grid from the file. For A → A it uses
conservative centered differences and omits stencils touching either pole.
For both C outputs it measures velocity errors relative to the saved face targets
and uses flux divergence and circulation curl directly on those faces.

Recompute metrics without rerunning MPI or replacing the plots:

```bash
era=tests/ERA5_test
(
  source config/conda-runtime.sh
  conda activate "${CONDA_ENV:-mpiNetCDF}"
  python "$era/python_scripts_for_diagnostics_input_preparation_and_plotting/plot_era5_helmholtz.py" \
    --input "$era/INPUT/ERA5_test.nc" \
    --output "$era/AtoA/OUTPUT/ERA5_test_phi_psi_time001.nc"
)
```

Add `--plot-dir "$era/AtoA/OUTPUT/plots"` to redraw the plots.

### Compare settings without replacing a run

The scripts reuse output names. For a separate ERA5 case, copy the
namelist and share the original input. For example, use `--a-to-c`
and vary `velocity_interpolation_order` between 2, 4, 6 and 8.
Velocity interpolation is bypassed in A → A and C → C.

```bash
era="$PWD/tests/ERA5_test"
case_dir=$(mktemp -d "$era/run.XXXXXX")
mkdir -p "$case_dir/AtoC"
cp "$era/AtoC/flowsieve.in" "$case_dir/AtoC/"
ln -s "$era/INPUT" "$case_dir/INPUT"
# Edit "$case_dir/AtoC/flowsieve.in" here.
set -o pipefail
TEST_DIR="$case_dir" MPI_NPROCS=4 "$era/run_scripts/run_helmholtz_decomp_test.sh" --a-to-c
```

## GLORYS test: global surface currents

Place the single-record file in `tests/GLORYS_test/INPUT/GLORYS_test.nc`.
Only `uo` and `vo` with dimensions `(time, latitude, longitude)`, their
coordinates and a scalar `depth` are needed. For a multi-level download,
select the surface level and drop the depth dimension, keeping its value.
Run `MPI_NPROCS=4 tests/GLORYS_test/run_scripts/run_helmholtz_decomp_test.sh --all` after
[preparing the runtime](#prepare-the-runtime).

The launcher decodes packed `uo` and `vo` to m/s at the file's scalar depth
(0.494 m). The 4,320 × 2,041 grid starts at 80°S. The global solver needs
both poles, so preparation adds 120 southern rows at 1/12° spacing and
writes a separate 4,320 × 2,161 file in `INPUT/AtoA/`. Both velocities
are zero on land and in the added rows. This is a global zero extension,
not a no-flow boundary condition along coastlines.

Keep the prepared file for C → C diagnostics. Its `ocean_mask` selects
centers with two valid velocity components. A face is included only when
both neighboring centers are wet. See the [example maps](Examples.md).

## ROMS test: regional ocean currents

Place the single-record file in `tests/ROMS_test/INPUT/ROMS_test.nc`.
From the repository root, after the build and environment setup:

```bash
MPI_NPROCS=4 ./tests/ROMS_test/run_scripts/run_helmholtz_decomp_test.sh
```

This fixture has rectilinear 2-D `lon_rho` and `lat_rho` coordinates. The
test decomposes `ubar_eastward/vbar_northward` and `u_eastward/v_northward`
at the single `s_rho` level. It uses `solver_type='mg'`, factors
`8, 4, 2, 1`, and `rel_tol=1d-12`. Use `PETSC_OPTIONS="-ksp_view"` to
inspect the hierarchy. The native A-grid solve fits velocities directly at
RHO points. All four velocity components are filled with zero on land
**before** solving. To use harmonic extension instead, keep
`do_land_fill=.true.` and set all four horizontal methods to `'harmonic'`.
The example sets ten relaxation sweeps with a zero initial value.
Change one setting at a time: compare zero versus harmonic fill with the
same discretization, then compare the two discretizations with the same
fill. The native option changes the exterior boundary conditions too.
The [regional boundary convention](About-this-code.md)
differs from ERA5. This is not a test of rotated or general curvilinear grids.

The default output is `AtoA/OUTPUT/ROMS_test_phi_psi_time001.nc`.
The checks compare time, depth, coordinates and masks to the input. RMS errors are area-weighted over wet cells.
Divergence and curl use only fully wet stencils without wrapping longitude.
The decomposition file keeps the wet mask and masks the unfiltered velocity
diagnostics. It stores the full solved φ and ψ over ocean and land. Filtering
reloads these values unchanged. Regenerate older decompositions that contain
missing potentials on land; the filter cannot recover those values.

### ROMS A → C with interpolated velocities

```bash
MPI_NPROCS=4 ./tests/ROMS_test/run_scripts/run_helmholtz_decomp_test.sh --a-to-c
```

This runs the same fixture in `tests/ROMS_test/AtoC/`. Its own
namelist sets `output_grid='C'` without changing A → A.
In `AtoC/OUTPUT/ROMS_test_phi_psi_c_time001.nc`, the fields
`input_ubar_eastward`, `input_vbar_northward`, `input_u_eastward` and
`input_v_northward` are the interpolated inputs **before decomposition**.
Each `curlFree_` and `divFree_` pair sums to its corresponding face target
up to the fit error. The script checks second-order interpolation against
neighbor averages, then evaluates the conservative operators on saved faces.

For either C output, U uses `lon_u` and center latitudes; V uses center
longitudes and `lat_v`. The potential φ stays at centers and ψ lives at
corners (`lon_u`, `lat_v`). C → C copies the original input faces without
interpolating. See [Helmholtz operators](About-this-code.md#helmholtz-solvers-and-differentiation-operators)
for boundary conditions, masks and the equations.

## Run the executable directly

For other data, copy the closest example, edit the paths and variable names
and create the specified `OutputPath`. Relative paths resolve against the
**working directory**, not the location of the redirected file. For example,
to run ERA5 without plotting:

```bash
exe="$PWD/build/FlowSieve_Fortran/FlowSieve_Fortran"
(
  cd tests/ERA5_test/AtoA
  mkdir -p OUTPUT
  "${MPIEXEC_PATH:-mpirun}" -n 4 "$exe" < flowsieve.in
)
```

The executable does not need Conda. If you activated `mpiNetCDF` and its base
layer manually, run `conda deactivate` twice first and check `command -v mpirun`.
A direct launch uses `-n`, not `MPI_NPROCS`.

Each input `name.nc` produces `name_phi_psi_time001.nc` (A → A, C → A or C → C)
or `name_phi_psi_c_time001.nc` (A → C) when
`do_helmholtz=.true.` and `name_filt_time001.nc` when `do_filtering=.true.`.
Later records use `002`, `003` and so on. With `do_helmholtz=.false.` the
driver **reads** matching decomposition files from `OutputPath`.

## Notebook reports and local files

For ERA5, GLORYS and ROMS, `--all` also runs the comparison notebook. MOM6 runs
its native notebook with `--c-to-c` or `--all`. The source `Diagnostic.ipynb`
files stay in each case's `python_scripts_for_diagnostics_input_preparation_and_plotting/`
folder. The launcher saves `Diagnostic.executed.ipynb` and `Diagnostic.txt`
in `build/tests/<case>/` (for example, `build/tests/ERA5_test/`). NetCDF header
dumps go under that directory by mode. With a separate `TEST_DIR`, header
dumps stay in the corresponding mode's `OUTPUT/` and the notebooks are skipped.
Git ignores these generated files, including the contents of `build/tests/`.

## Launcher variables

| Variable | Meaning and default |
| --- | --- |
| `MPI_RANKS`, `MPI_NPROCS` | Under Slurm, both follow `SLURM_NTASKS` (64 if unset). Outside Slurm use `MPI_NPROCS`. |
| `MPIEXEC`, `MPIEXEC_PATH` | Launcher name (default `mpirun`) or an explicit executable path, which takes precedence. |
| `FLOWSEIVE_EXE` | Absolute path to an alternative executable. The spelling matches the scripts. |
| `TEST_DIR` | Alternate case root with its own `INPUT/`. The launcher copies a missing `<mode>/flowsieve.in` once; existing mode namelists are preserved. |
| `CONDA_INIT_SCRIPT`, `CONDA_ENV` | Initialization script (default `$HOME/runConda.sh` if present) and environment (default `mpiNetCDF`). |
| `CONDA_DEACTIVATE_COUNT` | Layers to exit before MPI. Default `2`; use `1` for a single active layer. |
| `PYTHON` | Python command, default `python` in the activated environment. |
| `MPI_OUTPUT` | Optional additional analytical log file. Each run saves its own `OUTPUT/run.out`. |
| `PETSC_OPTIONS` | Additional PETSc options. Production launchers request a convergence reason and fail on nonconvergence. |

## Interpret the diagnostics

- Use `verbose=.true.` to compare assembly, level, decomposition and total
  time with the same input and rank count. The Fortran total excludes
  Python generation and plotting.
- Check the PETSc convergence reason for each solve. MG reports one outer
  solve per velocity pair and depth; nested solvers report one per level. LSQR can stop on
  `CONVERGED_RTOL_NORMAL`. This is not a bound on wind reconstruction error.
  Reaching `max_iterations` alone does not prove convergence.
- For either CG solver, verbose output includes the relative normal residual
  recomputed from the final potentials when the right-hand side is nonzero.
  For normal equations `Hx = g`, this is `‖Hx − g‖₂ / ‖g‖₂`. It can differ
  from the iterative estimate used by PETSc. Compare the reconstruction
  and derivative errors below when evaluating different solver types.
- In `OUTPUT/diangnostic.txt`, the `u - reconstructed u` and
  `v - reconstructed v` rows report target minus the sum of the two parts
  (m/s). The target is the original field for A → A and C → C, the saved
  interpolated faces for A → C, and independently averaged centers for
  C → A. Check both RMS and maximum absolute error.
- For `divFree_div` and `curlFree_curl` (s⁻¹), compare **conservative FD**
  on centered output and **finite volume** on face output. The other rows
  apply different stencils and need not give the same residuals.
- **C → A caveat:** averaging the two parts can preserve their sum without
  preserving zero divergence under a centered stencil. In the four-rank
  MOM6 run, C → A had RMS velocity errors below 1.4e−13 m/s but RMS
  divergence of the divergence-free part was 8.38e−7 s⁻¹, about 4.27% of
  the centered input's RMS divergence. On C → C faces the finite-volume
  residual was 2.14e−18 s⁻¹. Use C → C when testing the native flux identity.
  These are observations for the reference record, not pass thresholds.

For example, inspect a run without launching MPI again:

```bash
out=tests/MOM6_test/CtoA/OUTPUT
grep -E 'Linear solve converged|PROFILE total runtime|Ending program' "$out/run.out"
grep -E ' - reconstructed |divFree_div|curlFree_curl' "$out/diangnostic.txt"
```

### Reading the figures

All maps use the zero-centered `cmocean.balance` palette. Blue is negative,
red is positive and gray marks missing samples. Input and reconstructed
velocities share a scale. Only colors saturate: RMS and maxima use the
unclipped data.

In `helmholtz_components.png`, the first row shows eastward velocity and
the second northward velocity. The left column shows the divergence-free
part and the right the curl-free part. Read each color bar separately:
the two parts may differ substantially in magnitude. ROMS adds the
`barotropic_` or `sigma_` prefix to the filename.

The shared plotter uses the widest zero-symmetric interval within the signed
3rd and 97th percentiles. For one-sided data it uses the larger absolute endpoint. Errors and derivative residuals have
their own scales. PNG exports use 300 DPI up to one million grid points,
450 DPI above one million and 600 DPI above four million. See the
[ERA5 and GLORYS maps](Examples.md) for examples.

- Compare numerical magnitudes using the labels, not just the colors. Small residuals confirm
  consistency of the matched operators, not uniqueness of the physical split.
  A → A uses centered metric products; both C outputs use face integrals.
- All production cases use area-weighted RMS. For compatibility, the
  shared derivative keys ending in `_l2` also denote area RMS. Standalone
  and analytical `production_*` metrics use ordinary sample RMS, maxima
  and unnormalized derivative L2 norms. Compare the same grid, operator, mask and norm.
- A tight solver tolerance improves the velocity fit, not necessarily the
  independent divergence and curl. PETSc's iterative stopping estimate can
  fall below the tolerance even if the explicitly recomputed residual does not.
