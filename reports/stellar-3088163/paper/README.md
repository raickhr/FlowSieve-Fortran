# FlowSieve-Fortran: A Parallel Framework for Coarse-Graining Vector Fields on the Sphere

**FlowSieve-Fortran contributors** · Prepared with OpenAI Codex (GPT-6.3 Astra)

FlowSieve-Fortran is a modified Fortran implementation of the original
[FlowSieve](https://github.com/husseinaluie/FlowSieve) code by Benjamin A. Storer and Hussein Aluie.
The modifications include a PETSc-based Helmholtz solver and support for
collocated A grids and staggered C grids.
The original code is licensed under [OSL-3.0](https://github.com/husseinaluie/FlowSieve/blob/master/licence.md).

[Read the HTML report](https://newcoarsegraining.readthedocs.io/en/latest/stellar/FlowSieve-Stellar.html)
· [Results and CSVs](../README.md)

To read the report offline, open `FlowSieve-Stellar.html` in a browser
with the `figures/` directory beside it. The HTML and LaTeX versions use
the same maps. No web server is required.

**Disclaimer.** Manual review of the numerical results, text and figures is ongoing. Verify the findings independently before use. No responsibility is accepted for the consequences of using this report. When reporting a suspected error, cite the page, equation, table or figure.

The filter approximates the generalized spherical vector convolution of [Aluie (2019)](https://doi.org/10.1007/s13137-019-0123-9) by filtering the two Helmholtz potentials, following [FlowSieve (Storer and Aluie, 2023)](https://doi.org/10.21105/joss.04277). The continuous filter commutes exactly with divergence and curl on the full sphere. The report measures how closely this property holds for the discrete operators on longitude–latitude A and C grids. Five velocity fields from ERA5, GLORYS, ROMS and MOM6 give ten comparisons per derivative; an analytical field adds two separate checks.

The 1,500 km experiment ran in Stellar AMD job 3088163 (four nodes, 384 ranks). The charts are editable TikZ in the LaTeX source. The two filtering PNGs and 38 Helmholtz JPEGs come from the Stellar job archive. Section 6 covers the six C-to-C cases (H1–H6). Appendix A covers all A-to-A, A-to-C and C-to-A cases (H7–H19). Each plate pairs the velocity reconstruction with divergence and curl checks. Velocity maps use reconstructed minus input, whereas the signed filter residual uses the filtered derivative minus the derivative of filtered velocity. The corresponding input records and stencils are described in Sections 3.4 and 3.5. The input NetCDF files are not needed to build this report.

## Build the PDF

From this directory in a checkout, or from an extracted source ZIP, run:

```sh
pdflatex -halt-on-error FlowSieve-Stellar.tex
pdflatex -halt-on-error FlowSieve-Stellar.tex
```

Tested with TeX Live 2024. Use a full TeX distribution with newtx, TeX Gyre Heros, TikZ, booktabs, fancyhdr, microtype, hyperref and geometry. No code execution, network access, external bibliography, NetCDF inputs or MPI runs are needed to typeset the manuscript. The numbers in the text, charts and tables describe a fixed run, not a live connection to the CSVs.

## Evidence for the report

- `helmholtz.csv`: 19 velocity fits, iterations, residuals, RMS and maximum velocity errors in m/s, and derivative residuals in inverse seconds.
- `filtering.csv`, `curl.csv`: 12 native-grid comparisons per derivative, including area-weighted RMS, maxima, relative errors, cell counts and latitude bounds. Components are the scalar control; Helmholtz denotes filtered potentials.
- `timings.csv`: 56 Fortran invocations. Each row is one launch. A mode's scalar inputs use their own computational dimensions. Seconds are from PROFILE lines in the archived per-mode logs, not the duplicate suite transcript. The archive is not redistributed.

In the checkout, the CSVs are one level above the paper directory. In the ZIP, all four CSVs are alongside the LaTeX source.

## Timing definitions

- `total_s`: rank-zero elapsed time from after MPI startup to before teardown. Sum once per launch; exclude all subphase columns from this sum. Runtime printed to milliseconds. No full Slurm elapsed time or scaling estimate is inferred.
- `grid_setup_s`: grid setup/broadcast timer. `decomp_s`: Helmholtz decomposition phase. `mg_s`: nested MG solve timer(s); semicolon-separated values are the ROMS barotropic and sigma solves in order.
- `direct_s`: direct filter and synchronization barrier, before gather and output. An empty field denotes an inapplicable timer.
- `decomposition` rows are H, `filter_only` rows P, and `components*` rows S. The latter include derivative references as well as component controls. Both ROMS fields share H and P per mode.

Source archive: `stellar-3088163.MxaUeCoq.zip`. SHA-256: `685cf15fc64ce79561f671ed870ab38fe1d345e4e7de4f68cc30b36f197235b5`.

[Verification workflow](../../../tests/HPC.md) · [Published numerical tables](../README.md)

Panel letters are editable vector overlays in the LaTeX and HTML, not changes to the archived maps. Each Helmholtz plate uses (a)–(f) for velocity and (g)–(j) for derivatives, in reading order.
