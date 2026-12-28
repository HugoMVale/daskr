# github-Windows

AMD64 Family 25 Model 1 Stepping 1, AuthenticAMD, Windows, 2026-12-24; threads of LAPACK: 1.

Times in ms; the fastest solver in bold. -: not run, too slow.

## Full matrix, with `jac`

| Equations | dense | dense LAPACK |
| ---: | ---: | ---: |
| 10 | **0.11** | 0.13 |
| 20 | **0.20** | 0.24 |
| 50 | **0.72** | 0.81 |
| 100 | 3.24 | **2.50** |
| 200 | 19.5 | **9.91** |
| 400 | 163 | **50.7** |
| 800 | 1211 | **280** |

## Full matrix, finite differences

| Equations | dense | dense LAPACK |
| ---: | ---: | ---: |
| 10 | **0.13** | 0.15 |
| 20 | **0.26** | 0.30 |
| 50 | **1.35** | 1.43 |
| 100 | 7.80 | **6.99** |
| 200 | 56.9 | **47.6** |
| 400 | 481 | **368** |

## Full band, 2000 equations, with `jac`

| Half-bandwidth | banded | banded LAPACK | KLU |
| ---: | ---: | ---: | ---: |
| 1 | 13.2 | 22.2 | **12.8** |
| 5 | **15.9** | 26.2 | 18.6 |
| 10 | **20.1** | 32.1 | 28.2 |
| 20 | **31.2** | 47.3 | 53.6 |
| 50 | **81.6** | 99.5 | 175 |
| 100 | 222 | **184** | 487 |

## Heat equation in 2D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.64 | 1.00 | 0.44 | **0.42** | 0.66 | 0.66 |
| 400 | 4.78 | 7.26 | **2.59** | 2.71 | 4.36 | 4.04 |
| 1600 | 34.8 | 48.8 | **13.4** | 31.5 | 35.1 | 24.1 |
| 6400 | 358 | 385 | **101** | 297 | 369 | 166 |
| 25600 | 4548 | 3534 | **769** | 3717 | 11770 | 1107 |

## Heat equation in 3D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 14.1 | 21.9 | 3.26 | **1.67** | 2.65 | 8.90 |
| 1728 | 182 | 186 | 37.8 | **8.10** | 11.4 | 64.8 |
| 4096 | 1370 | 874 | 277 | **25.3** | 46.2 | 243 |
| 13824 | 18480 | 9519 | 5055 | **144** | 215 | 1799 |

## Food web in 2D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 3.84 | 6.59 | 2.71 | 48.4 | 2.75 | **2.10** |
| 800 | 29.1 | 45.9 | 16.7 | 168 | 13.5 | **9.71** |
| 3200 | 255 | 299 | 128 | 636 | 125 | **57.3** |
| 12800 | 4334 | 3427 | 1107 | 2674 | 2149 | **362** |

