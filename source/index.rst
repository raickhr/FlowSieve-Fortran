FlowSieve-Fortran
=================

`FlowSieve-Fortran on GitHub <https://github.com/raickhr/FlowSieve-Fortran>`_

FlowSieve-Fortran is a modified Fortran implementation of the original
`FlowSieve <https://github.com/husseinaluie/FlowSieve>`_ code by Benjamin A. Storer and Hussein Aluie.
The modifications include a PETSc-based Helmholtz solver and support for
collocated A grids and staggered C grids.

The code separates ocean currents and atmospheric winds by
physical length scale on the sphere. The goal is to preserve **divergence
and vertical curl**: taking either derivative after filtering velocity
should give the same result as filtering that derivative directly.

.. container:: report-link

   `Read the scientific report <stellar/FlowSieve-Stellar.html>`_

   Compare both filtering methods on A and C grids, inspect the reconstruction
   maps and see timings from four Stellar AMD nodes. The :doc:`report guide
   <Scientific-report>` links directly to each result.

Start here
----------

* **Try the code without downloading data.** :doc:`Quickstart` walks through
  a generated velocity field, its Helmholtz decomposition and a 1,500 km filter.
* **Use your own NetCDF file.** Choose the :doc:`horizontal vector
  <Filtering-Vector>` or :doc:`scalar <Filtering-Scalar>` workflow, then
  adapt a :doc:`namelist <Configuration>`.
* **Inspect existing results.** Compare the :doc:`ERA5 and GLORYS filtering
  maps <Filtering-Examples>` or check :doc:`velocity reconstruction <Examples>`.
* **Understand the mathematics.** Start with :doc:`About-Coarse-Graining`
  and follow the :doc:`discrete operators and PETSc solver <About-this-code>`.

Why filter potentials instead of velocity components?
-----------------------------------------------------

East and north change direction across the sphere. Averaging velocity
components independently can therefore introduce divergence into a
divergence-free current. FlowSieve-Fortran approximates the spherical convolution of
`Aluie (2019) <https://doi.org/10.1007/s13137-019-0123-9>`_ in three steps:

1. **Decompose** velocity into a curl-free part described by the velocity
   potential φ and a divergence-free part described by the streamfunction ψ.
2. **Filter** both potentials with the same spherical kernel at the chosen
   diameter. :doc:`Reuse the saved potentials <Filtering-Vector>` to try
   other diameters without another solve.
3. **Reconstruct** the filtered velocity at cell centers (A grid) or on
   cell faces (C grid).

The continuous identity holds on the full sphere for a fixed kernel that
depends only on angular distance. On a grid, quadrature, discrete derivatives
and boundaries can leave a residual. For example, on the ERA5 A grid at
1,500 km, the relative RMS divergence error fell from 13.249% for component
filtering to 0.0715% for potential filtering.

.. figure:: figures/ERA5_AtoA_filtering_1500km.png
   :alt: ERA5 divergence maps and residuals for the component and potential filters on the A grid.

   ERA5 winds at 10 m. The bottom row compares errors by latitude and
   location. The two residual maps have different color scales.
   :doc:`Read the comparison and reproduce the plots <Filtering-Examples>`.

Scientific references
---------------------

* Hussein Aluie (2019). `Convolutions on the sphere: commutation with differential operators <https://doi.org/10.1007/s13137-019-0123-9>`_.
  *GEM – International Journal on Geomathematics*, **10**, 9.
  See Sections 6 and 7 of the `open manuscript <https://arxiv.org/abs/1808.03323>`_.
* Benjamin A. Storer and Hussein Aluie (2023).
  `FlowSieve: A Coarse-Graining Utility for Geophysical Flows on the Sphere <https://doi.org/10.21105/joss.04277>`_.
  *Journal of Open Source Software*, **8** (84), 4277.

.. toctree::
   :hidden:
   :caption: Get started

   Quickstart
   Building-this-code
   Running

.. toctree::
   :hidden:
   :caption: Filtering and validation

   About-Coarse-Graining
   Tutorials
   Helmholtz validation <Examples>
   Scientific-report

.. toctree::
   :hidden:
   :caption: Reference

   Configuration
   About-this-code
   GitHub repository <https://github.com/raickhr/FlowSieve-Fortran>
