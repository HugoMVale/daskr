---
title: Building and installing
---

The library needs a Fortran 2018 compiler (tested with gfortran 13 and later, and flang),
and no other library.

## With meson

```sh
meson setup builddir --prefix=$HOME/.local -Dbuild_tests=true -Dbuild_examples=true
meson compile -C builddir
meson test -C builddir
meson install -C builddir        # library, C header, Fortran modules, pkg-config, licenses
```

Without `--prefix`, the installation is in `/usr/local`.

The options (`meson configure builddir` lists them all):

| Option             | Values                                | Default | Meaning |
|--------------------|---------------------------------------|---------|---------|
| `lapack`           | `enabled`, `disabled`                 | `disabled` | Build the library `daskr_lapack`: linear solvers with LAPACK, for Fortran and C. It uses OpenBLAS if it is found, or else the LAPACK of the system (Accelerate on macOS). |
| `klu`              | `enabled`, `disabled`                 | `disabled` | Build the library `daskr_klu`: sparse linear solver with KLU, of SuiteSparse (LGPL), for Fortran and C. |
| `superlu`          | `enabled`, `disabled`                 | `disabled` | Build the library `daskr_superlu`: sparse linear solver with the sequential SuperLU, 5.3 or later (BSD), for Fortran and C. |
| `build_shared`     | `true`, `false`                       | `false` | Build a shared library instead of a static one (see below). |
| `build_tests`      | `true`, `false`                       | `false` | Build the tests (Fortran and C), and the reference tests. |
| `build_examples`   | `true`, `false`                       | `false` | Build the examples (Fortran and C), which are also tests, of the suite `example`. |
| `build_benchmark`  | `true`, `false`                       | `false` | Build the [benchmark](https://github.com/HugoMVale/daskr/tree/main/benchmark) against SUNDIALS IDA and the original DASKR. `sundials_prefix` is the directory of SUNDIALS. |

The libraries `daskr_lapack`, `daskr_klu` and `daskr_superlu` are static, and need a static `daskr`.

**Do not use OpenBLAS 0.3.34 on Windows.** Its matrix product can crash on processors AMD Zen 4 and
Zen 5 ([OpenBLAS issue 6013](https://github.com/OpenMathLib/OpenBLAS/issues/6013)), and with it the
solvers of `daskr_lapack`, from some hundred equations. Version 0.3.33 works.

Installation puts the libraries in the library directory of meson, the header in
`include/daskr/daskr.h`, the Fortran module files in `include/daskr`, and the licenses in
`share/licenses/daskr` (MIT, BSD, and LGPL for the SPARSKIT part; if you distribute a program with
`daskr`, see [`NOTICE.md`](https://github.com/HugoMVale/daskr/blob/main/NOTICE.md)). The library directory is `lib`, `lib64`, or, on Debian and Ubuntu,
`lib/x86_64-linux-gnu` (with the name of the architecture). `--libdir=lib` in `meson setup` makes it
`lib` everywhere.

`meson test -C builddir --setup=valgrind` runs the tests under Valgrind, if `valgrind` was found when the
build directory was configured. Use a debug build.

### Compiling a program

`pkg-config` knows the paths and the libraries. If the prefix is not a standard one, tell it
where to look: `export PKG_CONFIG_PATH=<library directory>/pkgconfig`. The `pkg-config` of conda works
only if the library directory is `lib`: use `--libdir=lib`.

| Program | Command |
| ------- | ------- |
| Fortran | `gfortran prog.f90 $(pkg-config --cflags --libs daskr)` |
| Fortran, with KLU (`use daskr_klu`) | `gfortran prog.f90 $(pkg-config --cflags --libs daskr_klu)` |
| Fortran, with SuperLU (`use daskr_superlu`) | `gfortran prog.f90 $(pkg-config --cflags --libs daskr_superlu)` |
| Fortran, with LAPACK (`use daskr_lapack`) | `gfortran prog.f90 $(pkg-config --cflags --libs daskr_lapack)` |
| C | `gcc prog.c $(pkg-config --cflags --libs daskr)` |

By hand, for Fortran: `-I<prefix>/include/daskr -L<library directory> -ldaskr`; with KLU
`-ldaskr_klu -ldaskr -lklu`; with SuperLU `-ldaskr_superlu -ldaskr -lsuperlu`; with LAPACK `-ldaskr_lapack -ldaskr -lopenblas`. For C, the include
directory is `<prefix>/include`, and `-lgfortran -lm` are needed, too.

The module files belong to one compiler: compile the program with the one that compiled the library.
If that is flang, link programs in C with flang, too: the file of `pkg-config` has the runtime library
only for gfortran.

### In another meson project

With the library in `subprojects/daskr`, or installed:

```meson
daskr_dep = dependency('daskr', fallback: ['daskr', 'daskr_dep'])
executable('prog', 'prog.f90', dependencies: daskr_dep)
```

For a program in C, add `link_language: 'fortran'`. The other libraries are `daskr_klu`,
`daskr_superlu` and `daskr_lapack` (as subproject: `daskr_klu_dep` and so on, with
`default_options: ['klu=enabled']`).

**Static and shared library.** By default the library is static, and it is the library for
Fortran programs, which need its module files. With `-Dbuild_shared=true` the library is
shared and exports **only the functions of the C API** (the
Fortran module procedures stay hidden, so that they cannot clash with those of another
library in the same process), and it has no module files. A shared build is for C and C++ programs and for bindings to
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
daskr = { git = "https://github.com/HugoMVale/daskr", tag = "v0.4.0" }
```

fpm does not build `daskr_lapack`, `daskr_klu` and `daskr_superlu`.
