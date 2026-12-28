"""Copies original/preconds/dbanpre.f and dilupre.f with the finite-difference increment of
the library (`difference_increment`, in src/daskr_increment.f90), which is that of the direct
methods of DASKR (`DJACD`, in ddaskr.f). The original one of the preconditioners is lost by
rounding if a component is zero. Nothing else changes, so that make_reference.sh can compare the
rest bit by bit.

Usage: python preconditioners_with_increment.py <original/preconds> <output directory>
"""
import re
import sys
from pathlib import Path

increment = re.compile(
    r"^( +)DEL = SQUR\*MAX\((ABS\(Y\((N|JJ)\)\)), ?(ABS\(H\*YPRIME\(\3\)\)), ?ABS\(1\.(?:D)?0/REWT\(\3\)\)\)$",
    re.M,
)

for name in ["dbanpre.f", "dilupre.f"]:
    text = (Path(sys.argv[1]) / name).read_text()
    text, n = increment.subn(r"\1DEL = MAX(SQUR*MAX(\2, \4),\n     *            1.0D0/REWT(\3))", text)
    if n != 2:
        sys.exit(f"preconditioners_with_increment.py: {n} increments in {name}, expected 2")
    (Path(sys.argv[2]) / name).write_text(text)
