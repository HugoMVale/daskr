# Licenses of daskr

SPDX expression: `MIT AND BSD-3-Clause AND LGPL-2.1-or-later`

| Part | Copyright | License |
|------|-----------|---------|
| The modernized library, except the parts below | 2025-2026 HugoMVale | MIT: `LICENSE` |
| DASKR, on which the library is based, and `original/`, except the parts below | 2002 The Regents of the University of California | BSD type: `original/LICENSE` (installed as `LICENSE-DASKR`) |
| SPARSKIT: `src/daskr_sparskit.f90`, `original/preconds/dsparsk.f`, `original/preconds/ssparsk.f` | 2005 the Regents of the University of Minnesota; author Yousef Saad | LGPL 2.1 or later: `LICENSE-SPARSKIT` |

## SPARSKIT

`daskr` contains a subset of SPARSKIT, a tool kit for sparse matrices by Yousef Saad
(<https://www-users.cse.umn.edu/~saad/software/SPARSKIT/>). Only the incomplete LU
preconditioner uses it, but it is part of every build of the library.

The file `src/daskr_sparskit.f90` was modified by HugoMVale, from May 2025 on: translated from
FORTRAN 77 to a Fortran 2018 module, reduced to the routines that the library needs, and without
input and output. It is free software: you can redistribute it and modify it under the terms of
the GNU Lesser General Public License as published by the Free Software Foundation, version 2.1
or (at your option) any later version. It is distributed WITHOUT ANY WARRANTY, without even the
implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.

The routines came with DASKR, whose files do not state the license of SPARSKIT. The terms
here are those of the current SPARSKIT, which has the same routines.

### If you distribute a program or a package with daskr

Your own code can have any license. In short (the license text decides):

- say that the program contains SPARSKIT code under the LGPL, and include `LICENSE-SPARSKIT`, and
  the notices of the other two licenses;
- give the source code of the SPARSKIT part, with your changes if you made any, or say where it
  is. A link to the version of `daskr` that you use is the simple way;
- the users must be able to replace that part by a modified one. This is so if the program loads
  the shared library of `daskr`. If `daskr` is linked statically, and your program is not open
  source, offer its object files, so that it can be linked again;
- your terms must allow the users to modify the program for their own use, and to reverse engineer
  it for debugging these modifications.
