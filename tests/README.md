# FlowSieve-Fortran: Helmholtz and filtering tests

FlowSieve-Fortran is a modified Fortran implementation of the original
[FlowSieve](https://github.com/husseinaluie/FlowSieve) code by Benjamin A. Storer and Hussein Aluie.
The modifications include a PETSc-based Helmholtz solver and support for
collocated A grids and staggered C grids.

Each production case has a shared `INPUT/` directory, two launchers in
`run_scripts/`, and Python tools in
`python_scripts_for_diagnostics_input_preparation_and_plotting/`.
Each grid pair has its own namelist and results.

The case launchers call shared runners for [decomposition](common/run_scripts/run_helmholtz_case.sh) and [filtering](common/run_scripts/run_filtering_case.sh).
[Shared Python tools](common/python_scripts/) handle plots, numerical checks,
and ERA5/GLORYS/ROMS C-grid input preparation. Run the separate
[interpolation unit test](unit_tests/helmholtz_interpolation.F90) from the
repository root with `make interpolation-test` using the same `MKMF_TEMPLATE`
as the production build.

| Case | Grid pairs | Input |
| --- | --- | --- |
| [Analytical production](Analytical/Production/) | AtoA, AtoC, CtoA, CtoC | Generated for each mode |
| [ERA5](ERA5_test/) | AtoA, AtoC, CtoC | `INPUT/ERA5_test.nc` |
| [GLORYS](GLORYS_test/) | AtoA, AtoC, CtoC | `INPUT/GLORYS_test.nc` |
| [ROMS](ROMS_test/) | AtoA, AtoC, CtoC | `INPUT/ROMS_test.nc` |
| [MOM6](MOM6_test/) | CtoC, CtoA, AtoA | `INPUT/MOM6_ocean_out_test.nc` |

For example, [analytical CtoA](Analytical/Production/CtoA/) contains:

```text
CtoA/
├── flowsieve.in
└── OUTPUT/
    ├── run.out
    ├── diangnostic.txt
    ├── plots/
    └── NetCDF results
```

The [standalone reference](Analytical/Standalone/) keeps its Fortran in
`source_code/` and has one `flowsieve.in` and `OUTPUT/` directly in the case
directory, with no grid-pair subdirectory. It runs separately.

## Run a case

See the [ERA5 and GLORYS walkthrough](https://newcoarsegraining.readthedocs.io/en/latest/Filtering-Examples.html)
for input requirements, commands and example maps. The
[four-node benchmark](../reports/stellar-3088163/README.md) covers all cases.

Each production case keeps its Python entry point (`run_filtering.py`) beside
its own diagnostic scripts. From the repository root, for example:

```bash
case_dir=tests/ROMS_test
# Also required for older decompositions that masked land potentials:
"$case_dir/run_scripts/run_helmholtz_decomp_test.sh" --all
"$case_dir/run_scripts/run_filtering_test.sh" --all
"$case_dir/run_scripts/run_filtering_test.sh" --c-to-c --plots-only
```

Filtering accepts `--a-to-a`, `--c-to-c` or `--all` (default: both native
grids). Each native grid has a separate `filter_only.in` with a **1,500 km**
diameter and automatic tanh width. It reads the existing potentials from
`OUTPUT/`; `flowsieve.in` is reserved for the original solve. The default
is four MPI ranks. Set `--length` or `LENGTH_KM` for a one-run override.
ROMS tests the barotropic pair and the fixture's single sigma level.
`make filtering-production-test` runs the five filtering launchers without
repeating any decomposition. Use `--diagnostics-only` to reuse matching Fortran
outputs for all passes, or `--plots-only` to redraw a
saved comparison. Install [test requirements](requirements.txt) in the same
Conda environment.

**All filtering runs in Fortran.** The [driver](common/python_scripts/component_filter.py)
stages velocity components, divergence and vertical curl as scalar NetCDF fields.
Each grid has a separate `filter_components.in` with no vector fields and
`do_helmholtz = .false.`. A grids use one pass for all four variables.
C grids use four passes: U faces, V faces, divergence centers and curl
corners. They share the potential pass's transition width. The separate
`filter_only.in` pass reloads saved potentials and reconstructs velocity.
For each derivative D, compare the Fortran-filtered scalar D(u) with
D of the filtered velocity for both methods. Python only stages inputs,
differentiates, scores and plots. C curl is circulation divided by dual-cell
area, not a center-interpolated estimate.
Global scoring stops at ±75° and excludes kernels that reach padded polar
rows. [Regional scoring](common/python_scripts/regional.py) never wraps in longitude.
Zero-extend velocity before taking derivatives. GLORYS C retains the exact
coastal face values interpolated from zero-extended centers for the solve.
The staged fields are complete: scalar namelists disable a second land fill
so nonzero coastal divergence and curl survive on dry stencils. Use the wet
mask for scoring only. ROMS, MOM6 and GLORYS center scores require a wet
center and four wet neighbors. C curl requires the four adjacent centers
to be wet, including across the global longitude seam.
At open ROMS and MOM6 borders, exclude the full tanh support (half the
diameter plus four transition widths) plus two cells for derivatives.
The solver retains φ and ψ everywhere, including land. The filter reads
them unchanged. Filtered scalars, potentials and velocities can spread onto
land; both derivatives are evaluated before applying any scoring mask. Diagnostic
maps show excluded cells in gray. Only scored cells contribute to RMS,
maxima and color limits. The NetCDF fields themselves are not clipped.
Older regional decompositions with missing land potentials require a fresh
solve. The reader rejects these files rather than inventing a zero extension.

Maps go to each grid's `OUTPUT/plots/` as `filtering_<field>_<diameter>km.png`
(divergence) and `curl_<field>_<diameter>km.png`.
Signed colorbars use the largest zero-symmetric range inside the 3rd and
97th percentiles of the scored cells; residuals have separate scales.
For one-sided fields the larger absolute endpoint is used instead.
Clipping affects plots only. The grid's `OUTPUT/` contains:

- `run_filt_only_test.out`: combined log for all Fortran passes.
- `<stem>_filt_time001.nc`: filtered potentials and reconstructed velocities.
- `components*.in`, `components*.nc`: effective scalar namelists, inputs and
  Fortran outputs (`*_filt_time001.nc`). C-grid filenames include the field
  name; ROMS sigma files have a separate `_sigma` stem. These files are
  replaced on each run, so use the matching diameter for diagnostics-only.
- `filtering_<field>_<diameter>km.nc` and matching CSV: divergence fields,
  comparison weights and numerical scores. Only positive weights count.
- `curl_<field>_<diameter>km.nc` and matching CSV: the corresponding curl
  comparison with its own grid, reference RMS, areas and scored cell count.

## Standalone filtering regressions

These optional checks exercise several filter diameters and transitions.
They are separate from the 1,500 km production suite.

After building the production executable and preparing the test Conda
environment, run `MPI_NPROCS=4 make filtering-test` from the repository
root. No external inputs or previous solves are needed. The
[filter tests](common/python_scripts/test_filtering.py) generate their own NetCDF
cases, namelists and logs under `build/tests/filtering/`. Figures are in
`Analytical/Production/<mode>/OUTPUT/plots/` (dots in AtoA).

- **Land treatment:** a small island has zero input velocity and nonzero
  filtered values. A potential supported only on that island must affect
  the adjacent ocean on both grids. A missing saved potential must fail.
- **Curl commutation:** compare scalar-filtered curl with curl recovered
  from filtered potentials on A and C. The manufactured test requires
  area-weighted relative RMS error below 0.1% on each grid.
- **dots.png:** single-cell impulses at both poles, 45° N and the
  equator, on the 0° and 180° meridians, using both longitude conventions.
  The 1,200 and 2,400 km top hats must match the exact spherical caps.
  The plot uses a local equidistant projection for the larger diameter.
- **Reference sums:** compare all five transition modes and two diameters against
  [independent Fortran all-cell sums](unit_tests/filter_reference.F90) on
  global and regional grids, including perturbed longitude spacing.
  Also check single-precision storage of a regular 1/12° longitude axis
  and sampled sums for both centered and staggered potentials.
- **commutation.png:** filter the divergence of a manufactured velocity
  as a scalar, and independently differentiate the velocity recovered
  from filtered potentials. Use conservative centered differences on A
  and finite-volume fluxes on C. Compare 75° S–75° N to avoid undefined
  polar stencils. Check auto (plotted) and latitude modes below 0.1% at
  1° with a 1,600 km filter. Independently retain the original legacy
  refinement check: below 1% at 0.25° and at least a threefold reduction from 1°. The
  divergence-free component is separately checked to roundoff.

### Compare divergence using saved production potentials

With the matching AtoA and CtoC inputs and previous time001 outputs in
place, run the [saved comparison](common/python_scripts/saved_commutation.py):

```bash
MPI_NPROCS=4 make filtering-saved-test                         # analytical and ERA5, 1600 km
MPI_NPROCS=4 make filtering-saved-test CASES=glorys LENGTH_KM=100
MPI_NPROCS=4 make filtering-saved-test CASES=analytical TRANSITION=latitude TRANSITION_FACTOR=0.75
MPI_NPROCS=4 make filtering-saved-test CASES=analytical TRANSITION=fixed TRANSITION_KM=80
```

The default is `TRANSITION=auto`. Use `TRANSITION=minimum` to test the
smallest noncollapsed grid spacing or `TRANSITION=legacy` to reproduce
the previous 10 km transition and 0.55-diameter cutoff. Each mode has a
separate output name. The comparison band shrinks for broad filters to
avoid undefined polar stencils. A run requires at least one safe row.

No solver is launched. For each grid the first pass takes divergence of
the **original** velocities and filters it as a scalar. An independent
pass reads the saved potentials, filters them, reconstructs both velocity
components, sums the curl-free and divergence-free parts, and takes
divergence. Both paths use conservative centered differences on A and
finite-volume fluxes on C. The script checks input/output agreement,
sampled scalar and potential convolutions, and velocity reconstruction.
It reports the measured discrepancy, not an exact-equality assertion.

In `build/tests/filtering/`, each `saved_*km/` directory contains
`divergence.nc` with both sides, their signed difference (scalar minus
vector), and the area weights used for RMS within 75° S–75° N. GLORYS
uses the original global zero extension and scores fully wet divergence stencils only.
Each native grid has its own PNG in `OUTPUT/plots/`. Only the plot is subsampled
for large grids. This separate target is not part of `make test`, since
it requires prior runs.

### Additional global multi-scale comparison

Run `MPI_NPROCS=4 make filtering-methods-test` after the global production
solves. The [comparison](common/python_scripts/compare_methods.py) runs Fortran
with the same automatic tanh scale for three quantities:

1. Reference: filter the original divergence as a scalar.
2. Components: filter eastward and northward velocity as separate scalars,
   with no basis rotation, then calculate divergence.
3. Helmholtz: filter both saved potentials, reconstruct velocity, then
   calculate divergence. The manufactured case uses its known potentials.

No C-grid component is interpolated to centers. U and V are filtered
on their respective axes with the original center-grid transition width.
The comparison excludes polar boundary stencils. GLORYS uses the global
zero extension for all three paths and fully wet divergence stencils for the statistics.
Both errors are reference minus method, divided in RMS by the same
area-weighted reference RMS. The comparison reports both errors without
assuming which method will be better.

The suite covers A and C on the analytical, manufactured and ERA5 fields
at 1,600 km and GLORYS at 100 and 1,000 km. Results are under
`build/tests/filtering/methods/`: `metrics.csv`, `summary.png` and a
full-resolution `comparison.nc` per grid. Maps go to the case plot folders. Set `REUSE=1`
to reuse previous auto-mode reference and Helmholtz results if the
production inputs, solver outputs and filter have not changed. Run
`make filtering-methods-plots` to redraw plots alone. The per-launch
timeout defaults to 1,800 seconds; override with `FILTER_TIMEOUT_SECONDS`.

To test one diameter on all four cases, use
`MPI_NPROCS=4 make filtering-methods-test LENGTH_KM=3000`. This writes
`metrics_3000km.csv` and `summary_3000km.png` without replacing the default
summary. The comparison keeps centers within ±75° and narrows that band
when the full kernel cutoff would reach a padded polar diagnostic.
If the default comparisons are present, `make filtering-methods-plots LENGTH_KM=3000`
also produces `lengths_3000km.png` and `lengths_3000km.csv`. These re-score
each case on the intersection of its valid rows across diameters and check
that the coordinates, area weights and transition width match. Compare
the absolute residual and the RMS of filtered divergence separately:
a rising percentage need not imply a larger absolute error.

## Running the production suite

After [building FlowSieve-Fortran](https://newcoarsegraining.readthedocs.io/en/latest/Building-this-code.html) and
[preparing Conda and MPI](https://newcoarsegraining.readthedocs.io/en/latest/Running.html#prepare-the-runtime), place
the four local NetCDF inputs in the paths above. From the repository root,
choose the runner matching your build:

```bash
./tests/run_all_tests_macos.sh    # 4 ranks
./tests/run_all_tests_kumo.sh     # 18 ranks
./tests/run_all_tests_gaea.sh     # Slurm task count (64 by default)
./tests/run_all_tests_stellar.sh  # Slurm task count (64 by default)
```

All four runners reuse the executable. Choose ranks with `--ntasks`
under Slurm or `MPI_NPROCS` outside Slurm. Run Gaea inside an allocation. On
**Stellar AMD**, [build on the login node](../build_in_stellar.sh) and follow
the [Slurm instructions](HPC.md#stellar-amd). Both Stellar and Gaea
support [scratch staging and compact reports](HPC.md#optional-scratch-staging-on-either-cluster).

The suite checks 16 Helmholtz configurations and 40 Fortran filter runs
at 1,500 km and collects 12 divergence comparisons in
`build/tests/fortran-filter-checks.csv` and 12 curl comparisons in
`build/tests/fortran-curl-checks.csv`. Unlike `make test`, it excludes the
standalone reference. For one mode without external data:

```bash
MPI_NPROCS=4 tests/Analytical/Production/run_scripts/run_helmholtz_decomp_test.sh --c-to-a
```

Select one supported mode with `--a-to-a`, `--a-to-c`, `--c-to-a`, or
`--c-to-c`. Use `--all` to run every mode in that case. ERA5, GLORYS and ROMS
CtoC use the interpolated faces saved by AtoC, so run AtoC first if its
output is missing. MOM6 AtoA prepares a centered input from the native faces.
The launchers preserve edits to each mode's `flowsieve.in`.

GLORYS uses one surface record of packed `uo` and `vo`. The launcher
decodes the velocities to m/s in `INPUT/AtoA/GLORYS_test.nc` without changing
the source. The global solver expects both poles, so the test adds 120 rows
south of 80°S at the original 1/12° spacing. It solves with zero velocity on
land and added rows, not a coastal boundary condition. Diagnostics use the
prepared `ocean_mask` (both neighbors wet on faces), not the solver's global
mask. Keep the prepared A input alongside the C input for diagnostics.

See [Running](https://newcoarsegraining.readthedocs.io/en/latest/Running.html) for environment settings, diagnostics,
and comparison notebooks. The production launchers put generated notebook
copies and text reports in `build/tests/<case>/` and NetCDF header dumps
in `build/tests/<case>/<mode>/`. Source notebooks stay with the Python tools.
NetCDF data, run logs, diagnostic tables, plots and the contents of
`build/tests/` are ignored by Git. Rerunning a mode replaces its output.
