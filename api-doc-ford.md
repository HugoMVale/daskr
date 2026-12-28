---
project: daskr
license: mit
summary: daskr is a differential-algebraic system solver with rootfinding
src_dir: src
         extras
         example
         test
page_dir: doc
output_dir: _site
extra_mods: iso_fortran_env:https://gcc.gnu.org/onlinedocs/gfortran/ISO_005fFORTRAN_005fENV.html
            iso_c_binding:https://gcc.gnu.org/onlinedocs/gfortran/ISO_005fC_005fBINDING.html#ISO_005fC_005fBINDING
source: true
proc_internals: true
graph: true
coloured_edges: true
print_creation_date: true
creation_date: %Y-%m-%d %H:%M %z
project_github: https://github.com/HugoMVale/daskr
author: H. M. Vale, 
        P. N. Brown,
        A. C. Hindmarsh,
        L. R. Petzold
github: https://github.com/HugoMVale/
email: 57530119+HugoMVale@users.noreply.github.com
dbg: true
predocmark: >
docmark_alt: #
predocmark_alt: <
md_extensions: markdown.extensions.toc
---
`daskr` solves systems of differential-algebraic equations
\(G(t, y, \dot{y}) = 0\) with variable-order BDF methods, direct (dense, banded, sparse) or
Krylov linear solvers, and root finding. It is a modernization of the Fortran 77 code
DASKR.

The Fortran API is the module [[daskr]]: a [[daskr_solver]] configured with a
[[daskr_config]], with the procedures of the problem and a linear solver, such as
[[banded_solver]] or [[krylov_solver]]. Its operations return a [[daskr_status]]. The programs in `example/` show complete uses; the
C API is described in [Use from C](page/c.html).

Guides: [Building and installing](page/building.html), [Use from Fortran](page/fortran.html),
[Use from C](page/c.html), [Choosing a linear solver](page/linear-solvers.html),
[Migration](page/migration.html), [Thread safety](page/thread-safety.html) and
[Status codes](page/status-codes.html).
