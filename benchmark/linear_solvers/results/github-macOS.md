# github-macOS

Apple M1 (Virtual), Darwin, 2026-12-24; threads of LAPACK: 1.

Times in ms; the fastest solver in bold. -: not run, too slow.

## Full matrix, with `jac`

| Equations | dense | dense LAPACK |
| ---: | ---: | ---: |
| 10 | 0.10 | **0.09** |
| 20 | 0.19 | **0.16** |
| 50 | 0.66 | **0.56** |
| 100 | 2.88 | **1.60** |
| 200 | 19.9 | **6.20** |
| 400 | 185 | **27.4** |
| 800 | 1451 | **114** |

## Full matrix, finite differences

| Equations | dense | dense LAPACK |
| ---: | ---: | ---: |
| 10 | 0.13 | **0.12** |
| 20 | 0.30 | **0.28** |
| 50 | **1.20** | 1.21 |
| 100 | 6.58 | **5.59** |
| 200 | 53.0 | **39.6** |
| 400 | 510 | **362** |

## Full band, 2000 equations, with `jac`

| Half-bandwidth | banded | banded LAPACK | KLU |
| ---: | ---: | ---: | ---: |
| 1 | 13.8 | 16.4 | **12.7** |
| 5 | **17.5** | 21.2 | 19.4 |
| 10 | **23.8** | 27.0 | 26.9 |
| 20 | **35.4** | 35.5 | 45.6 |
| 50 | **79.9** | 80.7 | 147 |
| 100 | 206 | **180** | 532 |

## Heat equation in 2D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.50 | 0.64 | 0.35 | **0.25** | 0.58 | 0.43 |
| 400 | 4.00 | 4.28 | 2.32 | **1.76** | 4.05 | 2.74 |
| 1600 | 25.4 | 27.5 | **10.2** | 16.6 | 24.9 | 13.4 |
| 6400 | 252 | 278 | **81.3** | 165 | 264 | 87.0 |
| 25600 | 3679 | 4125 | 622 | 2225 | 8107 | **607** |

## Heat equation in 3D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 512 | 7.89 | 10.9 | 2.41 | **1.09** | 2.06 | 4.24 |
| 1728 | 129 | 221 | 33.1 | **5.28** | 9.11 | 31.5 |
| 4096 | 980 | 1498 | 229 | **15.7** | 37.0 | 118 |
| 13824 | 32480 | 38010 | 8618 | **126** | 288 | 1342 |

## Food web in 2D, finite differences

| Equations | banded | banded LAPACK | KLU | Krylov, none | Krylov, banded | Krylov, ILU |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 3.71 | 4.29 | 2.68 | 49.1 | 2.43 | **1.82** |
| 800 | 24.3 | 32.8 | 16.7 | 147 | 12.7 | **9.60** |
| 3200 | 360 | 422 | 183 | 976 | 151 | **83.4** |
| 12800 | 4772 | 6681 | 1618 | 3736 | 2952 | **532** |

