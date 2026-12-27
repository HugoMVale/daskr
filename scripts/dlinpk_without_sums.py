"""Copies original/solver/dlinpk.f (LINPACK, and the BLAS routines that it needs) without
ddot and dnrm2. make_reference.sh and the benchmark take these two from reference_sums.f90,
with the sums of the library: no duplicate symbols, and no difference between the two codes
that comes from the order of the sums.

Usage: python dlinpk_without_sums.py <dlinpk.f> <output.f>
"""
import re
import sys

KEEP = {"dgefa", "dgesl", "dgbfa", "dgbsl", "daxpy", "dcopy", "dscal", "idamax"}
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
    sys.exit(f"dlinpk_without_sums.py: found {sorted(found)}, expected {sorted(KEEP)}")
with open(sys.argv[2], "w") as f:
    f.writelines(out)
