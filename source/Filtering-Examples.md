# Filtering ERA5 winds and GLORYS currents

Does taking a derivative before filtering give the same result as taking
it afterwards? These examples compare **horizontal divergence** and
**vertical curl** at a filter diameter of **1,500 km**. ERA5 illustrates
the calculation at cell centers. GLORYS shows what changes when velocity
is on faces and the grid includes land. The [commutation identities](About-Coarse-Graining.md#what-commutation-means)
explain why the Helmholtz method is the vector filter and independent
component filtering is the control.

## What the maps compare

Read the top row from left to right. Each panel uses the same color scale:

1. **Reference:** compute the derivative of the original velocity, then
   filter that scalar.
2. **Components:** filter eastward and northward velocity as separate
   scalars, then take the derivative.
3. **Helmholtz:** filter the saved velocity potential φ and streamfunction
   ψ, reconstruct velocity, then take the derivative.

The bottom row shows RMS error by latitude and the two signed differences
**reference minus result** in s⁻¹. The error maps have **different color
scales**. Compare their percentages, not the intensity of the colors.
Each percentage is 100 times the area-weighted RMS difference divided by
the area-weighted RMS of the reference on the same cells. This measures
commutation, not [unfiltered velocity reconstruction](Examples.md).

The figures and tables are from
[Stellar AMD job 3088163](Scientific-report.rst#reproduce-the-comparisons)
on four nodes with 384 MPI ranks. The commands use four ranks for a local
run. The reported errors are examples, not acceptance thresholds.
The [scientific report](Scientific-report.rst) also covers the analytical
field, ROMS and MOM6, including the ROMS case where the divergence error
increases on the C grid.

## ERA5: 10 m winds

After [building FlowSieve-Fortran](Building-this-code.md) and
[preparing the runtime](Running.md#prepare-the-runtime), put the
[ERA5 record](Running.md#era5-test-global-10-m-winds) with `u10` and `v10`
in `tests/ERA5_test/INPUT/ERA5_test.nc`. From the repository root:

```bash
export MPI_NPROCS=4
era=tests/ERA5_test/run_scripts
# Skip the decomposition if both prepared inputs and matching solves exist.
"$era/run_helmholtz_decomp_test.sh" --all
"$era/run_filtering_test.sh" --all --length 1500
```

On the **A grid**, both winds and both derivatives share cell centers.
The Fortran executable filters all four scalar fields together in one
pass, separate from the potential pass. The tanh transition width is
27.79 km. Longitude wraps, and the statistics use 75° S to 75° N without
a land mask.

| Grid | Derivative | Components (%) | Helmholtz (%) |
| --- | --- | ---: | ---: |
| A → A | Divergence | 13.249 | 0.071475 |
| A → A | Curl | 2.7538 | 0.042068 |
| C → C | Divergence | 13.254 | 0.029995 |
| C → C | Curl | 2.7399 | 0.029711 |

### A-grid divergence

The component error is 13.249% of the RMS filtered divergence. With
filtered potentials it is 0.071475% on the same 865,440 cells.

[![ERA5 A-grid divergence: scalar reference, two filtered wind estimates, latitude profile and errors](figures/ERA5_AtoA_filtering_1500km.png)](figures/ERA5_AtoA_filtering_1500km.png)

### A-grid curl

The curl comparison uses the same winds and cells but its own reference
RMS. The two percentages therefore describe errors relative to curl,
not to divergence.

[![ERA5 A-grid vertical curl and commutation errors for component and potential filtering](figures/ERA5_AtoA_curl_1500km.png)](figures/ERA5_AtoA_curl_1500km.png)

## GLORYS: surface currents

Place the [packed surface record](Running.md#glorys-test-global-surface-currents)
with `uo` and `vo` in `tests/GLORYS_test/INPUT/GLORYS_test.nc`. The
decomposition launcher decodes the currents and prepares both grids.
For both datasets, the A → C solve supplies the face velocities
for C → C; filtering runs on A → A and C → C only.

```bash
export MPI_NPROCS=4
glorys=tests/GLORYS_test/run_scripts
# Skip the decomposition if both prepared inputs and matching solves exist.
"$glorys/run_helmholtz_decomp_test.sh" --all
"$glorys/run_filtering_test.sh" --all --length 1500
```

On the **C grid**, U faces, V faces, divergence centers and curl corners
require four separate scalar passes. Each uses the potential pass's
9.26 km transition width. No velocity is averaged back to centers for
this comparison.

| Grid | Derivative | Components (%) | Helmholtz (%) |
| --- | --- | ---: | ---: |
| A → A | Divergence | 8.4448 | 0.020958 |
| A → A | Curl | 1.1897 | 0.061345 |
| C → C | Divergence | 8.4541 | 0.026210 |
| C → C | Curl | 1.1885 | 0.033561 |

### C-grid divergence

Divergence measures net flux through the cell faces divided by cell area.
The score includes 5,376,712 wet centers with four wet neighbors. The
raw currents are zero-extended onto land before interpolation. The test
keeps the resulting coastal face velocities and does not zero the
derivatives, solved potentials or filtered fields on land.

[![GLORYS C-grid divergence and errors at wet cell centers](figures/GLORYS_CtoC_filtering_1500km.png)](figures/GLORYS_CtoC_filtering_1500km.png)

### C-grid curl

Curl measures circulation around a corner divided by its dual-cell area.
The score includes 5,393,397 corners surrounded by four wet centers.
Gray cells are excluded from the statistics; they do not indicate missing
filtered values. The mask does not remove the influence of nearby land
within the filter footprint.

[![GLORYS C-grid vertical curl and errors at ocean corners](figures/GLORYS_CtoC_curl_1500km.png)](figures/GLORYS_CtoC_curl_1500km.png)

## Inspect or repeat a comparison

Each dataset uses **seven Fortran filtering launches**: two on A and
five on C. In each grid directory, `filter_only.in` reloads the potentials
and `filter_components.in` supplies the scalar template. Python prepares
inputs, computes derivatives and statistics, and plots the results. All
convolutions run in Fortran.

Look in `AtoA/OUTPUT/` or `CtoC/OUTPUT/` for the log
`run_filt_only_test.out` and the comparison files. For example, GLORYS
writes `filtering_glorys_1500km.csv` and `curl_glorys_1500km.csv`, matching
NetCDF files, and PNGs under `plots/`.

To repeat just one stage with matching local files, choose one command:

```bash
# Recompute scores and maps from saved Fortran outputs, without MPI.
tests/GLORYS_test/run_scripts/run_filtering_test.sh --c-to-c --length 1500 --diagnostics-only
# Redraw maps from the comparison NetCDF files, without recomputing scores.
tests/ERA5_test/run_scripts/run_filtering_test.sh --a-to-a --length 1500 --plots-only
```

The compact Stellar report does not include NetCDF files. Keep the original
inputs and full case outputs for these two workflows. See
[filtering saved results](Running.md#filtering-saved-production-results)
for other cases and [filter settings](About-Coarse-Graining.md) for the
diameter and transition rules.
