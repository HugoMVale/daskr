#!/usr/bin/env python3
"""Check that a shared library exports exactly the functions of the C API of daskr.

Usage: check_exports.py LIBRARY TOOL, where TOOL is `nm` (Linux and macOS) or `objdump`
(Windows). The functions of the C API are those declared in `c/include/daskr/daskr.h`. Any
other exported symbol (BLAS routines, Fortran module procedures, ...) is an error.
"""

import platform
import re
import subprocess
import sys
from pathlib import Path

HEADER = Path(__file__).resolve().parent.parent / "c" / "include" / "daskr" / "daskr.h"
# Linker-generated symbols that are not part of the library's own code
IGNORED = {"_init", "_fini", "_edata", "_end", "__bss_start", "_bss_start"}
# Import-library stubs that MinGW adds when linking against a DLL (e.g. OpenBLAS)
IGNORED_PREFIXES = ("__IMPORT_DESCRIPTOR_", "__NULL_IMPORT_DESCRIPTOR")


def exported_names(library: str, tool: str) -> list[str] | None:
    """Names of the symbols exported by `library`, or None if the tool failed."""
    if platform.system() == "Windows":
        command = [tool, "-p", library]
    elif platform.system() == "Darwin":
        command = [tool, "-gU", library]
    else:
        command = [tool, "-D", "--defined-only", library]
    print("Running:", " ".join(command))
    try:
        run = subprocess.run(command, capture_output=True, text=True)
    except OSError as error:
        print(f"Cannot run {tool}: {error}")
        return None
    if run.returncode != 0:
        print(f"{tool} failed with exit status {run.returncode}:\n{run.stderr}{run.stdout}")
        return None
    if platform.system() == "Windows":
        # Name table of the export directory: `[ 0] +base[ 1]  0000 name`
        table = run.stdout.partition("[Ordinal/Name Pointer] Table")[2]
        return re.findall(r"^\s*\[\s*\d+\]\s+\+base\[\s*\d+\]\s+[0-9a-fA-F]+\s+(\S+)",
                          table, re.MULTILINE)
    return [line.split()[-1] for line in run.stdout.splitlines() if line.strip()]


def declared_c_api() -> set[str]:
    """Names of the functions declared in the public C header."""
    text = HEADER.read_text(encoding="utf-8")
    return set(re.findall(r"^DASKR_EXTERN\b[^;(]*?\b(daskr_\w+)\s*\(", text, re.MULTILINE))


def main(library: str, tool: str) -> int:
    names = exported_names(library, tool)
    if names is None:
        return 1
    required = declared_c_api()
    if not required:
        print(f"No C API functions found in {HEADER}")
        return 1
    # Mach-O prefixes every C symbol with an underscore
    offset = 1 if platform.system() == "Darwin" else 0
    exported = {n[offset:] for n in names if n not in IGNORED
                and not n.startswith(IGNORED_PREFIXES)}
    missing = required - exported
    extra = exported - required
    if missing:
        print(f"{library} does not export {len(missing)} functions of the C API:")
        for n in sorted(missing):
            print("  " + n)
    if extra:
        print(f"{library} exports {len(extra)} symbols that are not in the C API:")
        for n in sorted(extra):
            print("  " + n)
    if missing or extra:
        return 1
    print(f"{library} exports exactly the {len(required)} functions of {HEADER.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
