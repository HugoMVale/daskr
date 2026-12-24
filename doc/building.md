---
title: Building and installing
---

The library needs a Fortran 2018 compiler (tested with gfortran 12 and later, and flang),
and no other library.

## With meson

```sh
meson setup builddir -Dbuild_tests=true -Dbuild_examples=true
meson compile -C builddir
meson test -C builddir
meson install -C builddir        # library, C header, Fortran modules, licenses
```

The options (`meson configure builddir` lists them all):

| Option             | Values                                | Default | Meaning |
|--------------------|---------------------------------------|---------|---------|
| `lapack`           | `enabled`, `disabled`                 | `disabled` | Build the library `daskr_lapack`: linear solvers with LAPACK, for Fortran and C. It uses OpenBLAS if it is found, or else the LAPACK of the system (Accelerate on macOS). |
| `klu`              | `enabled`, `disabled`                 | `disabled` | Build the library `daskr_klu`: sparse linear solver with KLU, of SuiteSparse (LGPL), for Fortran and C. |
| `build_shared`     | `true`, `false`                       | `false` | Build a shared library instead of a static one (see below). |
| `build_tests`      | `true`, `false`                       | `false` | Build the tests (Fortran and C), and the reference tests. |
| `build_examples`   | `true`, `false`                       | `false` | Build the examples (Fortran, and C as tests of the suite `example`). |
| `valgrind_tests`   | `true`, `false`                       | `false` | Run the tests under Valgrind (needs `valgrind`). |

The libraries `daskr_lapack` and `daskr_klu` are static, and need a static `daskr`.

Installation puts the library in the library directory of meson (`lib` or `lib64`), the header in `include/daskr/daskr.h`, the Fortran
module files in `include/daskr`, and the licenses in `share/licenses/daskr`.

**Static and shared library.** By default the library is static, and it is the library for
Fortran programs, which need its module files. With `-Dbuild_shared=true` the library is
shared and exports **only the functions of the C API** (the
Fortran module procedures stay hidden, so that they cannot clash with those of another
library in the same process). A shared build is for C and C++ programs and for bindings to
other languages; Fortran programs use the static library. (In a shared build, the Fortran
tests and examples of this repository link the objects of the library instead.)

## With fpm

```sh
fpm build --profile release
fpm test --profile release --flag "-std=f2018 -Wno-unused-dummy-argument"
fpm run --example example_heat --profile release
```

To use `daskr` in another fpm project:

```toml
[dependencies]
daskr = { git = "https://github.com/HugoMVale/daskr" }
```
