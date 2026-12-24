# github-Linux

INTEL(R) XEON(R) PLATINUM 8573C, Linux, 2026-12-24; threads of LAPACK: 1.

Times in ms; the fastest solver in bold. -: not run, too slow.

## Full matrix, with `jac`

| Equations | dense | dense LAPACK |
| ---: | ---: | ---: |
| 10 | **0.09** | 0.11 |
| 20 | **0.17** | 0.20 |
| 50 | 0.70 | **0.68** |
| 100 | 3.28 | **2.23** |
| 200 | 19.5 | **8.77** |
| 400 | 148 | **49.5** |
| 800 | 1314 | **280** |

## Full matrix, finite differences

| Equations | dense | dense LAPACK |
| ---: | ---: | ---: |
| 10 | **0.11** | 0.12 |
| 20 | **0.23** | 0.26 |
| 50 | 1.35 | **1.33** |
| 100 | 8.53 | **7.44** |
| 200 | 59.7 | **49.8** |
| 400 | 520 | **420** |

## Full band, 2000 equations, with `jac`

| Half-bandwidth | banded | banded LAPACK | KLU |
| ---: | ---: | ---: | ---: |
| 1 | 12.7 | 15.5 | **11.7** |
| 5 | **14.9** | 18.0 | 16.4 |
| 10 | **18.8** | 21.3 | 24.2 |
| 20 | **27.2** | 28.9 | 46.0 |
| 50 | 77.0 | **65.5** | 148 |
| 100 | 213 | **140** | 442 |

## Heat equation in 2D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.60 | 0.71 | 0.40 | **0.39** | 0.59 | 0.59 |
| 400 | 4.66 | 5.15 | **2.68** | 2.73 | 3.94 | 3.78 |
| 1600 | 32.6 | 31.8 | **13.2** | 31.6 | 29.7 | 22.6 |
| 6400 | 384 | 330 | **100** | 298 | 334 | 156 |
| 25600 | 5183 | 3151 | **759** | 3972 | 10990 | 1115 |

## Heat equation in 3D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 13.7 | 16.1 | 3.51 | **1.71** | 2.46 | 8.76 |
| 1728 | 184 | 151 | 38.3 | **8.50** | 10.6 | 65.2 |
| 4096 | 1152 | 728 | 247 | **27.0** | 43.1 | 244 |
| 13824 | 21640 | 8091 | 5825 | **151** | 193 | 1774 |

## Food web in 2D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 3.52 | 4.12 | 2.66 | 42.5 | 2.42 | **1.98** |
| 800 | 25.7 | 25.9 | 17.5 | 168 | 12.3 | **9.52** |
| 3200 | 264 | 233 | 130 | 703 | 112 | **56.2** |
| 12800 | 4247 | 2528 | 1104 | 3030 | 1996 | **384** |

