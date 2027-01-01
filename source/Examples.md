# ERA5 winds and GLORYS currents

These two tests ask the same question on different grids: does adding the
curl-free and divergence-free velocities recover the velocity supplied to
the solver? ERA5 compares velocities at cell centers. GLORYS compares
velocities on cell faces, before any interpolation back to centers.

For the next step, see [filtering ERA5 and GLORYS at 1,500 km](Filtering-Examples.md).
It compares filtering the two velocity components separately with filtering
their Helmholtz potentials.

In the reconstruction maps, read each row from left to right: input, reconstruction,
then error. The error panels have their own color bars. A strong color there
can represent a difference of less than a trillionth of a meter per second.
Select a figure to open or download the full-size JPEG.

## ERA5: 10 m winds at cell centers

The A → A test uses the original eastward and northward winds on a
1,440 × 721 grid. The area-weighted RMS reconstruction errors were
4.59 × 10⁻¹² m/s eastward and 4.50 × 10⁻¹² m/s northward.

[![ERA5 eastward and northward winds, reconstructed winds and errors](figures/ERA5_AtoA_velocity_reconstruction.jpg)](figures/ERA5_AtoA_velocity_reconstruction.jpg)

### Wind components

The left column shows the divergence-free wind and the right column shows
the curl-free wind. Add the two panels in each row point by point to recover
the reconstructed eastward **u** (top) or northward **v** (bottom) wind.
Each panel has its own scale in m/s so that weaker features remain visible.
Compare the color bars, not color intensity alone, to judge magnitude.

[![ERA5 divergence-free and curl-free eastward and northward wind velocities at cell centers](figures/ERA5_AtoA_helmholtz_components.jpg)](figures/ERA5_AtoA_helmholtz_components.jpg)

### Divergence and curl checks

The left column shows the original divergence and curl. The right column
tests the split with the same conservative centered differences used by
the solver. The RMS divergence of the divergence-free wind was
4.37 × 10⁻¹⁹ s⁻¹. The RMS curl of the curl-free wind was 5.14 × 10⁻¹⁹ s⁻¹.

[![ERA5 centered divergence and curl alongside their residuals](figures/ERA5_AtoA_decomposed_field_diagnostics.jpg)](figures/ERA5_AtoA_decomposed_field_diagnostics.jpg)

## GLORYS: ocean currents on staggered faces

The A → C test interpolates the zero-extended surface currents onto faces.
Gray marks locations excluded from the diagnostics, including faces with
a dry neighbor. The RMS errors against the interpolated velocities were
4.30 × 10⁻¹³ m/s eastward and 5.75 × 10⁻¹³ m/s northward. These errors
measure reconstruction, not the accuracy of the interpolation.

[![GLORYS surface currents on wet faces, reconstructed currents and errors](figures/GLORYS_AtoC_velocity_reconstruction.jpg)](figures/GLORYS_AtoC_velocity_reconstruction.jpg)

### Current components

The same four panels now show velocities at staggered locations: **u** on
east–west velocity faces and **v** on north–south velocity faces. Both
parts use the same wet-face mask. Their sum on each face gives the
reconstructed current, not the original cell-center observation.

[![GLORYS divergence-free and curl-free eastward and northward surface currents on wet faces](figures/GLORYS_AtoC_helmholtz_components.jpg)](figures/GLORYS_AtoC_helmholtz_components.jpg)

### Face-based checks

Here the matched check uses finite-volume fluxes and circulation.
The RMS divergence of the divergence-free current was 1.04 × 10⁻¹⁹ s⁻¹
and the RMS curl of the curl-free current was 7.88 × 10⁻²² s⁻¹.
These values test discrete consistency, not whether zero extension
models a particular coastline.

[![GLORYS finite-volume divergence and curl alongside their residuals](figures/GLORYS_AtoC_decomposed_field_diagnostics.jpg)](figures/GLORYS_AtoC_decomposed_field_diagnostics.jpg)

## Reproduce the figures

After [preparing the runtime and inputs](Running.md), run the two modes
from the repository root:

```bash
MPI_NPROCS=4 tests/ERA5_test/run_scripts/run_helmholtz_decomp_test.sh --a-to-a
MPI_NPROCS=4 tests/GLORYS_test/run_scripts/run_helmholtz_decomp_test.sh --a-to-c
```

The original PNGs are in `tests/ERA5_test/AtoA/OUTPUT/plots/` and
`tests/GLORYS_test/AtoC/OUTPUT/plots/`. This page uses smaller copies for
the web. The component maps were generated on macOS with four MPI ranks.
The reconstruction and derivative maps and their quoted RMS values are
from the 18-rank Kumo runs. Roundoff and solver iteration counts can vary
with the platform and rank count. The values are examples, not pass/fail
thresholds. See [Reading the figures](Running.md#reading-the-figures) for
plot scales and [the run guide](Running.md#interpret-the-diagnostics) for
the other derivative checks.
