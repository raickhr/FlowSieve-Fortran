# Spatial coarse-graining

How can we separate a broad ocean current from the smaller eddies it
carries without introducing artificial convergence or rotation? FlowSieve-Fortran
approximates [Aluie's spherical vector convolution](https://doi.org/10.1007/s13137-019-0123-9).
The filter attenuates small-scale variations while retaining the original
grid resolution.

## What commutation means

Write {math}`\overline{q}_\ell` for a field filtered at diameter
{math}`\ell`. On the full sphere, the continuous scalar and vector
convolutions with the same fixed, distance-dependent kernel
{math}`G_\ell` satisfy

```{math}
\begin{aligned}
\nabla_s\cdot\overline{\mathbf u}_\ell
  &= \overline{\nabla_s\cdot\mathbf u}_\ell, \\
\hat{\mathbf r}\cdot(\nabla_s\times\overline{\mathbf u}_\ell)
  &= \overline{\hat{\mathbf r}\cdot(\nabla_s\times\mathbf u)}_\ell .
\end{aligned}
```

Read each line from left to right: **filter then differentiate** gives
the same result as **differentiate then filter**. The first line preserves
a divergence-free flow. The second ensures that vertical vorticity computed
from the filtered current matches the filtered vorticity of the input.

These distinctions matter for energy budgets. A spurious divergence can
look like local pressure work even in a horizontally divergence-free flow.
Commutation alone does not establish energy conservation. The
[scientific report](Scientific-report.rst) explains the difference between
that artifact and physical energy transfer between scales.

## How the Helmholtz decomposition gives the vector filter

East and north vary with position on the sphere. Filtering these two
components as independent scalars generally gives a different result
from the spherical vector filter. Instead, FlowSieve-Fortran solves for two scalar
fields: the velocity potential
{math}`\phi` and streamfunction {math}`\psi`. With the
[solver's sign convention](About-this-code.md#helmholtz-solvers-and-differentiation-operators),
the original and filtered velocities are

```{math}
\begin{aligned}
\mathbf u &= -\nabla_s\phi + \nabla_s\psi \times \hat{\mathbf r}, \\
\overline{\mathbf u}_\ell &= -\nabla_s\overline{\phi}_\ell
                  + \nabla_s\overline{\psi}_\ell \times \hat{\mathbf r}.
\end{aligned}
```

The surface gradient is {math}`\nabla_s`, and {math}`\hat{\mathbf r}` is
the outward unit normal. The first term is curl-free; the second is
divergence-free. [Aluie, §§6–7](https://arxiv.org/abs/1808.03323) shows
why filtering these scalar potentials and reconstructing the velocity
implements the generalized vector convolution. This is why the vector
path needs a Helmholtz decomposition, but only once for a given input.
Enable `do_filtering=.true.` and either solve in the same run or
[reuse saved potentials](Filtering-Vector.md).

## What the numerical tests measure

For horizontal divergence or vertical curl, denoted by {math}`L`, the
signed residual is

```{math}
e = \overline{[L(\mathbf u)]}_\ell - L(\overline{\mathbf u}_\ell).
```

The first term is the reference. Each reported percentage is 100 times
the area-weighted RMS of {math}`e` divided by the area-weighted RMS of
the reference over the same cells. The tests repeat the comparison with
component-wise filtering as a control. Both paths run in Fortran.
A close reconstruction of the unfiltered velocity does not establish
commutation.

Discrete quadrature and differentiation can leave a nonzero difference.
Clipping the kernel at a regional boundary or changing its width with
latitude also changes the assumptions of the full-sphere result. The
[ERA5 and GLORYS maps](Filtering-Examples.md) show signed differences and
area-weighted relative RMS errors for both derivatives.

## What a filter length means

The length is a diameter in kilometres. For a 100 km filter, choose in
`&runtime`:

- `filter_kernel='tanh'` (default): the radial weight is 0.5 at 50 km.
  By default the grid sets the transition scale.
- `filter_kernel='top_hat'`: include all points at great-circle distance
  at most 50 km and no others. Use this for an exact circular footprint.

Both kernels use a normalized weighted average. At target point
{math}`i`, source cell {math}`j` has area {math}`A_j` and great-circle
distance {math}`d_{ij}` from the target:

```{math}
\overline{q}_\ell(i) =
\frac{\sum_j A_j G_\ell(d_{ij})\,q_j}{\sum_j A_j G_\ell(d_{ij})}.
```

Normalization preserves a constant scalar field. It does not guarantee
that the discrete filter commutes with a derivative. Global centers
use spherical areas between adjacent half-latitudes. Each longitude at a
pole represents one wedge of the polar cap. Land filling precedes the
filter; the filter does not renormalize over ocean points alone. Zero fill
applies to the raw input, not the solved potentials. The convolution can
spread a signal onto land, and those values are retained during recovery
and differentiation.

## Choose the tanh transition

Set these entries in the existing `&runtime` group:

```fortran
filter_kernel = 'tanh'
filter_transition = 'auto'
transition_factor = 1.0
```

The solver grid supplies east–west and north–south spacings in physical
units. The filter computes a scale **s** in km before distributing work
to MPI ranks. All requested diameters share that scale at a given target.

| `filter_transition` | How the scale is chosen |
| --- | --- |
| `'auto'` (default) | At each center take the larger of dx and dy. Use the smallest of those values over the full grid. This gives one width and avoids a vanishing polar dx. |
| `'minimum'` | Use the smallest spacing in either direction anywhere, ignoring collapsed longitude spacing at the poles. Even one row near a pole can make the transition poorly resolved elsewhere. |
| `'latitude'` | Use the root mean square of dx and dy at the target latitude. Evaluate separately at center and C-grid corner latitudes. |
| `'fixed'` | Use `transition_km`, e.g. 80.0, independent of the grid. |
| `'legacy'` | Reproduce the old 10 km scale and cutoff of 0.55 times the diameter. |

`transition_factor` multiplies only the first three choices. For example,
0.5 halves the automatic scale. Except in legacy mode, the cutoff is the
half-weight radius plus **4s**. For a 100 km diameter and 10 km scale
this is 90 km, not 55 km. The weight at the cutoff is about 0.000335.
The top hat ignores transition settings.

Use **auto** for a single physical kernel across the domain, or **fixed**
to compare the same kernel on different grids. A latitude-dependent
width is radial at each target but varies between targets, so filtering
and differentiation need not commute even in the continuum. For filters
narrower than a few grid cells, check the chosen width against the
requested radius: a wide transition changes the effective smoothing.

Filtered NetCDF files record `filter_transition` and the actual
`transition_km`. Latitude mode stores one value per output center row,
plus `corner_transition_km` for the physical C-grid corner rows, in
output latitude order without padding.

## Direct convolution and MPI

Global longitude wraps, counting each source once, even when the cap
contains an entire latitude circle. Regional boundaries are clipped and
the remaining weights are renormalized. MPI ranks own complete rows,
balanced by estimated neighborhood size. A rank can read source points
outside its band.

On regular longitude rows the code computes distances once per target
latitude and layout for the largest requested support, then reuses them
across scales. At each scale it applies the same nonzero weights to all
fields and levels on that layout. For the global tanh filter, a longitude
axis matching the uniform grid rounded to single-precision degrees (as in
GLORYS) uses the nominal uniform spacing. The top hat retains the stored
coordinates for its sharp cutoff. If the geometry is not translation
invariant, the code uses pointwise distances instead. This fallback
does not add an unstructured mesh reader.

## Which fields are filtered?

- [Scalars](Filtering-Scalar.md) and vertical velocity are averaged directly.
- For [horizontal vectors](Filtering-Vector.md), the filter acts on both
  potentials before velocity reconstruction. A-grid output uses centered
  potentials and conservative centered differences. C-grid output filters
  the velocity potential at centers and streamfunction at corners, then
  reconstructs face velocities with the finite-volume operator.
- With [vertical coordinates](Terrain-Following-Coordinates.md), filtering
  is horizontal at each level index. There is no vertical convolution.

## Check the filter

After the [build](Building-this-code.md) and [runtime setup](Running.md#prepare-the-runtime),
run `MPI_NPROCS=4 make filtering-test`. This checks spherical impulse
footprints, direct numerical sums and the difference between filtering
divergence and taking divergence after filtering. The latter is a
refinement test, not an exact discrete identity. See
`dots.png` and `commutation.png` in the analytical production grid’s
`OUTPUT/plots/` directory (dots on A). The manufactured curl check also
tests both grids. In the [ERA5 and GLORYS examples](Filtering-Examples.md),
the same Fortran executable filters both the scalar components and the
potentials, using separate namelists.

To check previous runs instead, use `MPI_NPROCS=4 make filtering-saved-test`
with analytical and ERA5 AtoA and CtoC outputs available. The scalar run
filters divergence computed from the original velocities. The independent
vector run reloads the saved potentials, filters them, reconstructs the
velocity and then computes divergence. No solve is repeated. See
`build/tests/filtering/saved_*km/divergence.nc` for both fields, their
difference and the area weights. For the saved GLORYS runs, add
`CASES=glorys LENGTH_KM=100`.

## Scientific background

- **Theory:** Hussein Aluie (2019).
  [Convolutions on the sphere: commutation with differential operators](https://doi.org/10.1007/s13137-019-0123-9).
  *GEM – International Journal on Geomathematics*, **10**, 9.
- **Original software:** Benjamin A. Storer and Hussein Aluie (2023).
  [FlowSieve: A Coarse-Graining Utility for Geophysical Flows on the Sphere](https://doi.org/10.21105/joss.04277).
  *Journal of Open Source Software*, **8**(84), 4277.
- **Further reading on geometry and commutation:** Chayut Teeraratkul and
  Hussein Aluie (2026). [Commutative Coarse-graining on the Sphere](https://arxiv.org/abs/2610.26896).
  Preprint, arXiv:2610.26896.
