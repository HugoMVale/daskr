"""Copies a file of the original DASKR without the functions that make_reference.sh and the
benchmark take from reference_sums.f90, with the sums of the library: `ddot` and `dnrm2` of
dlinpk.f, `ddwnrm` of ddaskr.f. So there are no duplicate symbols, and no difference between the
two codes that comes from the order of the sums.

Usage: python without_sums.py <dlinpk.f | ddaskr.f> <output.f>
"""
import re
import sys
from pathlib import Path

REMOVE = {"dlinpk.f": {"ddot", "dnrm2"}, "ddaskr.f": {"ddwnrm"}}
start = re.compile(r"^\s+(?:[a-z ]+\s)?(?:subroutine|function)\s+([a-z0-9_]+)", re.I)

source = Path(sys.argv[1])
remove = REMOVE[source.name]
out, found, keep = [], set(), True
for line in source.read_text().splitlines(keepends=True):
    m = start.match(line) if line[:1] not in tuple("cC*!") else None
    if m:
        name = m.group(1).lower()
        keep = name not in remove
        if not keep:
            found.add(name)
    if keep:
        out.append(line)
if found != remove:
    sys.exit(f"without_sums.py: found {sorted(found)}, expected {sorted(remove)}")
Path(sys.argv[2]).write_text("".join(out))
