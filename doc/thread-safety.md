---
title: Thread safety
---

The library has no global state: no `save`, no module variables that change, no `common`.
Distinct solvers (a `daskr_solver` in Fortran, a handle in C) can be used at the same time
from different threads. **One solver must not be used by two threads at the same time.**
The preconditioner objects (`banded_preconditioner`, ...) belong to one solver, too. User data
that several solvers share must be protected by the program. A callback must not call the
library on the solver that is calling it (that returns illegal input, in Fortran and in C). The
C tests include a test with concurrent handles, and the library was checked with Valgrind and
with the address, undefined behavior and thread sanitizers.
