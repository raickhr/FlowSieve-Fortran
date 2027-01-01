Scientific report
=================

`FlowSieve-Fortran: A Parallel Framework for Coarse-Graining Vector Fields on the Sphere <stellar/FlowSieve-Stellar.html>`_

FlowSieve-Fortran is a modified Fortran implementation of the original
`FlowSieve <https://github.com/husseinaluie/FlowSieve>`_ code by Benjamin A. Storer and Hussein Aluie.
The modifications include a PETSc-based Helmholtz solver and support for
collocated A grids and staggered C grids.

How closely does filtering commute with horizontal divergence and vertical
curl on longitude–latitude grids? The report compares filtering Helmholtz
potentials with filtering velocity components separately at 1,500 km.

Across ten field–grid pairs from ERA5, GLORYS, ROMS and MOM6, the median
reduction in relative RMS error was **99.4% for divergence** and **95.9% for
curl**. For the near-surface ROMS layer on the C grid, divergence error
instead rose from 1.06% to 4.48%. The analytical test is separate.
Manual verification of the report is ongoing.

Jump to a section
-----------------

* `Physical motivation and energy budgets <stellar/FlowSieve-Stellar.html#physics>`_
* `Commutation errors and Figure 1 <stellar/FlowSieve-Stellar.html#p4>`_
* `Results by field and grid <stellar/FlowSieve-Stellar.html#byfield>`_
* `Helmholtz validation and reconstruction maps <stellar/FlowSieve-Stellar.html#p6>`_
* `Performance on four Stellar AMD nodes <stellar/FlowSieve-Stellar.html#p7>`_

.. _reproduce-the-comparisons:

Reproduce the comparisons
-------------------------

Start with :doc:`Filtering-Examples` for the ERA5 and GLORYS commands
and plots. For the full suite, see the :ref:`Stellar AMD run instructions <stellar-run>`.

Download the archived results: :download:`velocity fits <../reports/stellar-3088163/helmholtz.csv>`,
:download:`divergence <../reports/stellar-3088163/filtering.csv>`,
:download:`curl <../reports/stellar-3088163/curl.csv>` and
:download:`timings <../reports/stellar-3088163/timings.csv>`.
The editable report and figures are in ``reports/stellar-3088163/paper/``.
