"""Copies the LINPACK routines of original/solver/dlinpk.f (dgefa, dgesl, dgbfa, dgbsl),
without the BLAS routines that the file also contains (daxpy, dcopy, dscal, ddot, dnrm2,
idamax). The benchmark links the original DASKR with the same BLAS as the modern library:
no duplicate symbols, and no difference between the two codes that comes from the BLAS.

Usage: python linpack_only.py <dlinpk.f> <output.f>
"""
import re
import sys

KEEP = {"dgefa", "dgesl", "dgbfa", "dgbsl"}
start = re.compile(r"^\s+(?:[a-z ]+\s)?(?:subroutine|function)\s+([a-z0-9_]+)", re.I)

with open(sys.argv[1]) as f:
    lines = f.readlines()
out, keep = [], False
for line in lines:
    m = start.match(line) if not line[:1] in "cC*!" else None
    if m:
        keep = m.group(1).lower() in KEEP
    if keep:
        out.append(line)
found = {m.group(1).lower() for l in out if (m := start.match(l))}
if found != KEEP:
    sys.exit(f"linpack_only.py: found {sorted(found)}, expected {sorted(KEEP)}")
with open(sys.argv[2], "w") as f:
    f.writelines(out)
