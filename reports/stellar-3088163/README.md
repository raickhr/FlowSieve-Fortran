# FlowSieve-Fortran · Stellar AMD: 1,500 km production results (job 3088163)

FlowSieve-Fortran is a modified Fortran implementation of the original
[FlowSieve](https://github.com/husseinaluie/FlowSieve) code by Benjamin A. Storer and Hussein Aluie.
The modifications include a PETSc-based Helmholtz solver and support for
collocated A grids and staggered C grids.

30 December 2026, 04:44 UTC · 4 nodes × 96 MPI ranks · 1,500 km tanh filter

[Read the full HTML report](https://newcoarsegraining.readthedocs.io/en/latest/stellar/FlowSieve-Stellar.html)
· [Manuscript and figures](paper/) · [Per-launch timings](timings.csv)

16 Helmholtz launches (19 PETSc solves), 40 Fortran filters and 24 comparisons passed the run checks.

Filtering the potentials gave lower relative RMS errors than filtering the
components in 11 of 12 divergence comparisons and all 12 curl comparisons.
The exception was ROMS sigma on the C grid: **4.4793%** for potentials and
**1.0635%** for components. These results describe this run, not a general
accuracy bound.

See the [ERA5 and GLORYS maps](https://newcoarsegraining.readthedocs.io/en/latest/Filtering-Examples.html) and the
[Stellar run and verification instructions](../../tests/HPC.md).
The tables below summarize the checked archive `stellar-3088163.MxaUeCoq.zip`.

## Filtering errors

For each operator, the error is the area-weighted RMS of the filtered derivative minus the derivative of filtered velocity, relative to the RMS of the filtered derivative.

Both methods and the reference use the same area weights on each grid. For center diagnostics ROMS, MOM6 and GLORYS require a wet center and four wet neighbors. ROMS and MOM6 also exclude the filter support (750 km + four transition widths) plus two grid cells at every open boundary. Global longitude wraps; global scores retain the ±75° polar guard. Analytical and ERA5 have no land mask. Gray areas on the maps are excluded from statistics, not missing filtered values.

Velocity is extended before differentiation, preserving GLORYS coastal face values. Neither derivative is zeroed again over land. Potentials and filtered fields retain land values. A-grid curl uses centers; C-grid curl uses dual-cell areas at corners surrounded by four wet centers where a land mask is available.

### Divergence commutation

![Divergence relative RMS errors](errors.png)

| Field | Grid | Components (%) | Helmholtz (%) | Scored cells |
|---|---|---:|---:|---:|
| Analytical | A | 2.8959 | 0.015489 | 27,136 |
| Analytical | C | 2.8978 | 0.025683 | 27,136 |
| ERA5 | A | 13.249 | 0.071475 | 865,440 |
| ERA5 | C | 13.254 | 0.029995 | 865,440 |
| ROMS barotropic | A | 3.7395 | 0.73691 | 838,419 |
| ROMS sigma | A | 1.0632 | 0.37235 | 838,419 |
| ROMS barotropic | C | 3.7553 | 3.6227 | 838,419 |
| ROMS sigma | C | 1.0635 | 4.4793 | 838,419 |
| MOM6 | A | 11.849 | 0.028789 | 3,695,929 |
| MOM6 | C | 11.86 | 0.082895 | 3,709,829 |
| GLORYS | A | 8.4448 | 0.020958 | 5,376,712 |
| GLORYS | C | 8.4541 | 0.02621 | 5,376,712 |

[Absolute RMS, maxima and scored latitude bands](filtering.csv)

### Curl commutation

![Curl relative RMS errors](curl.png)

| Field | Grid | Components (%) | Helmholtz (%) | Scored cells |
|---|---|---:|---:|---:|
| Analytical | A | 2.8959 | 0.015489 | 27,136 |
| Analytical | C | 2.848 | 0.043819 | 26,880 |
| ERA5 | A | 2.7538 | 0.042068 | 865,440 |
| ERA5 | C | 2.7399 | 0.029711 | 864,000 |
| ROMS barotropic | A | 0.22758 | 0.10976 | 838,419 |
| ROMS sigma | A | 0.28154 | 0.21599 | 838,419 |
| ROMS barotropic | C | 0.22869 | 0.16752 | 841,928 |
| ROMS sigma | C | 0.28177 | 0.2406 | 841,928 |
| MOM6 | A | 1.9434 | 0.021814 | 3,695,929 |
| MOM6 | C | 1.943 | 0.059327 | 3,712,515 |
| GLORYS | A | 1.1897 | 0.061345 | 5,376,712 |
| GLORYS | C | 1.1885 | 0.033561 | 5,393,397 |

[Absolute RMS, maxima and scored latitude bands](curl.csv)

## Helmholtz errors

Reconstruction RMS in m/s. Divergence of the solenoidal field and curl of the potential field in s⁻¹ use conservative differences on A outputs and finite volume on C outputs.

| Field | Mode | Iterations | Normal residual | U RMS | V RMS | Div RMS | Curl RMS |
|---|---|---:|---:|---:|---:|---:|---:|
| Analytical | AtoA | 100 | 8.817e-13 | 2.462e-13 | 2.286e-13 | 1.886e-21 | 1.879e-21 |
| Analytical | AtoC | 151 | 9.249e-13 | 1.249e-13 | 1.891e-13 | 9.207e-22 | 6.534e-22 |
| Analytical | CtoA | 151 | 9.247e-13 | 1.244e-13 | 1.338e-13 | 6.521e-10 | 1.103e-21 |
| Analytical | CtoC | 151 | 9.254e-13 | 1.251e-13 | 1.892e-13 | 9.130e-22 | 6.437e-22 |
| ERA5 | AtoA | 587 | 2.481e-12 | 4.942e-12 | 4.760e-12 | 4.370e-19 | 5.129e-19 |
| ERA5 | AtoC | 790 | 1.048e-11 | 5.035e-12 | 3.590e-12 | 2.605e-19 | 1.619e-20 |
| ERA5 | CtoC | 790 | 1.082e-11 | 6.219e-12 | 3.779e-12 | 2.607e-19 | 1.618e-20 |
| ROMS barotropic | AtoA | 71 | 9.126e-13 | 7.199e-14 | 8.148e-14 | 5.021e-21 | 3.391e-21 |
| ROMS sigma | AtoA | 77 | 8.192e-13 | 1.577e-13 | 1.655e-13 | 1.873e-19 | 7.828e-20 |
| ROMS barotropic | AtoC | 13 | 3.492e-13 | 1.057e-13 | 9.128e-14 | 2.535e-20 | 1.800e-22 |
| ROMS sigma | AtoC | 13 | 2.313e-12 | 1.428e-12 | 1.068e-12 | 4.317e-20 | 2.674e-21 |
| ROMS barotropic | CtoC | 13 | 3.438e-13 | 4.274e-14 | 2.823e-14 | 2.541e-20 | 1.811e-22 |
| ROMS sigma | CtoC | 13 | 2.288e-12 | 1.083e-12 | 6.912e-13 | 4.325e-20 | 2.675e-21 |
| MOM6 | AtoA | 143 | 1.367e-12 | 1.909e-13 | 1.623e-13 | 1.138e-18 | 8.631e-19 |
| MOM6 | CtoA | 16 | 1.330e-12 | 2.836e-13 | 1.930e-13 | 8.381e-07 | 2.550e-18 |
| MOM6 | CtoC | 16 | 1.331e-12 | 2.420e-13 | 1.829e-13 | 2.136e-18 | 1.295e-20 |
| GLORYS | AtoA | 1150 | 2.444e-12 | 3.725e-13 | 3.525e-13 | 8.305e-20 | 2.605e-20 |
| GLORYS | AtoC | 1793 | 1.110e-11 | 4.583e-13 | 6.302e-13 | 1.039e-19 | 7.874e-22 |
| GLORYS | CtoC | 1793 | 1.112e-11 | 4.615e-13 | 4.272e-13 | 1.035e-19 | 7.880e-22 |

[Reconstruction errors and maxima](helmholtz.csv)
