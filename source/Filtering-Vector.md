# Filter horizontal velocity

FlowSieve-Fortran filters the Helmholtz potentials φ and ψ and reconstructs the
horizontal velocity. This approximates the spherical convolution that
[commutes with divergence and curl](About-Coarse-Graining.md#what-commutation-means)
in the continuum. Discrete commutation is measured, not assumed.
Supplying eastward and northward velocities as two
scalars instead runs the component-wise control, not the vector filter.

Keep X and Y components paired by position in the vector
lists. Changing a filter length does not require changing the solver grid
or the interpolation orders.

See [ERA5 winds and GLORYS currents](Filtering-Examples.md) for complete
examples using the supplied namelists, including a component-wise control
and divergence and curl diagnostics.

## Reuse a saved decomposition

For centered or staggered winds, first run the decomposition with filtering off. Keep
the output file in `OutputPath`. To repeat only the filtering stage, edit
the existing groups of the [namelist](Configuration.md):

- In `&operations` set `do_helmholtz = .false.` and `do_filtering = .true.`.
- In `&runtime` set `nfilter = 2`.
- In `&filterLenList` set `list_filterLength = 100, 200`.

Run from the same case directory with matching input and potential files.
The program checks the time values, units, calendar and vertical levels
when reading the saved decomposition. It writes the new filtered result to
the file ending in `_filt_time001.nc`. Save a copy before repeating a run
with different scales.
