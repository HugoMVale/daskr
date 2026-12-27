#!/usr/bin/env python3
"""Check that a shared library exports exactly the functions of the C API of daskr.

Usage:
  check_exports.py LIBRARY TOOL   TOOL is `nm` (Linux and macOS) or `objdump` (Windows).
  check_exports.py --def          the file `daskr.def` only: no library is needed.

The functions of the C API are those declared in `c/include/daskr/daskr.h`. Any other
exported symbol (Fortran module procedures, ...) is an error. The export files of Linux and
macOS are patterns, but that of Windows, `daskr.def`, must list the functions. The mode
`--def` checks that it lists each of them once, so that a function that is missing there
fails on the other platforms too.
"""

import platform
import re
import subprocess
import sys
from pathlib import Path

DEF_FILE = Path(__file__).resolve().parent / "daskr.def"
HEADER = DEF_FILE.parent.parent / "c" / "include" / "daskr" / "daskr.h"
# Linker-generated symbols that are not part of the library's own code
IGNORED = {"_init", "_fini", "_edata", "_end", "__bss_start", "_bss_start"}
# GCC on macOS links its static support libraries libemutls_w (emulated thread-local
# storage) and libheapt_w (heap trampolines) into every dylib, and ld64 exports their
# symbols in spite of the export list. They are not code of daskr, and with the two-level
# namespace of macOS they cannot interpose the symbols of other libraries. Names as `nm`
# prints them, with the leading underscore of Mach-O.
IGNORED_DARWIN = {"___emutls_get_address", "___emutls_register_common",
                  "___gcc_nested_func_ptr_created", "___gcc_nested_func_ptr_deleted"}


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


def check_def() -> int:
    """Checks `daskr.def` against the header, as text."""
    required = declared_c_api()
    if not required:
        print(f"No C API functions found in {HEADER}")
        return 1
    lines = [line.strip() for line in DEF_FILE.read_text(encoding="utf-8").splitlines()
             if line.strip() and not line.lstrip().startswith(";")]
    if not lines or lines[0] != "EXPORTS":
        print(f"{DEF_FILE.name} does not begin with EXPORTS")
        return 1
    listed = lines[1:]
    problems = [f"missing: {n}" for n in sorted(required - set(listed))]
    problems += [f"not in the header: {n}" for n in sorted(set(listed) - required)]
    problems += [f"listed twice: {n}" for n in sorted(set(listed)) if listed.count(n) > 1]
    if problems:
        print(f"{DEF_FILE.name} does not list exactly the functions of {HEADER.name}:")
        for problem in problems:
            print("  " + problem)
        return 1
    print(f"{DEF_FILE.name} lists exactly the {len(required)} functions of {HEADER.name}")
    return 0


def main(library: str, tool: str) -> int:
    names = exported_names(library, tool)
    if names is None:
        return 1
    required = declared_c_api()
    if not required:
        print(f"No C API functions found in {HEADER}")
        return 1
    # Mach-O prefixes every C symbol with an underscore
    darwin = platform.system() == "Darwin"
    offset = 1 if darwin else 0
    ignored = IGNORED | IGNORED_DARWIN if darwin else IGNORED
    exported = {n[offset:] for n in names if n not in ignored}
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
    if sys.argv[1:] == ["--def"]:
        sys.exit(check_def())
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
