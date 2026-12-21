#!/usr/bin/env python3
"""Check that a shared library exports exactly the functions of the C API of daskr.

Usage:
  check_exports.py LIBRARY TOOL   TOOL is `nm` (Linux and macOS) or `objdump` (Windows).
  check_exports.py --lists        the export files only, as text: no library is needed.

The functions of the C API are those declared in `c/include/daskr/daskr.h`. Any other
exported symbol (BLAS routines, Fortran module procedures, ...) is an error. The mode
`--lists` checks that the three export files (`daskr.map` for ELF linkers, `daskr.exports`
for macOS, with a leading underscore, `daskr.def` for Windows) list exactly these
functions, each once, so that a typo in the file of another platform fails here too.
"""

import platform
import re
import subprocess
import sys
from pathlib import Path

EXPORT_DIR = Path(__file__).resolve().parent
HEADER = EXPORT_DIR.parent / "c" / "include" / "daskr" / "daskr.h"
# Linker-generated symbols that are not part of the library's own code
IGNORED = {"_init", "_fini", "_edata", "_end", "__bss_start", "_bss_start"}
# Import-library stubs that MinGW adds when linking against a DLL (e.g. OpenBLAS)
IGNORED_PREFIXES = ("__IMPORT_DESCRIPTOR_", "__NULL_IMPORT_DESCRIPTOR")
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


def listed_in_map(text: str) -> list[str]:
    """Names of the `global:` section of a version script."""
    section = re.search(r"\bglobal:(.*?)\blocal:", text, re.DOTALL)
    if section is None:
        return []
    body = re.sub(r"#.*", "", section.group(1))
    return re.findall(r"^\s*(\w+)\s*;", body, re.MULTILINE)


def listed_in_exports(text: str) -> list[str]:
    """Names of the symbols of the macOS list, which have a leading underscore."""
    names = [line.strip() for line in text.splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    return [n[1:] if n.startswith("_") else "!" + n for n in names]


def listed_in_def(text: str) -> list[str]:
    """Names after `EXPORTS` in a module definition file."""
    lines = [line.strip() for line in text.splitlines()
             if line.strip() and not line.lstrip().startswith(";")]
    if not lines or lines[0] != "EXPORTS":
        return ["!no EXPORTS line"]
    return lines[1:]


def check_lists() -> int:
    """Checks the export files against the header, as text."""
    required = declared_c_api()
    if not required:
        print(f"No C API functions found in {HEADER}")
        return 1
    readers = {"daskr.map": listed_in_map, "daskr.exports": listed_in_exports,
               "daskr.def": listed_in_def}
    status = 0
    for name, reader in readers.items():
        path = EXPORT_DIR / name
        try:
            listed = reader(path.read_text(encoding="utf-8"))
        except OSError as error:
            print(f"Cannot read {path}: {error}")
            status = 1
            continue
        problems = []
        problems += [f"missing: {n}" for n in sorted(required - set(listed))]
        problems += [f"not in the header: {n}" for n in sorted(set(listed) - required)]
        problems += [f"listed twice: {n}" for n in sorted(set(listed))
                     if listed.count(n) > 1]
        if problems:
            status = 1
            print(f"{path.name} does not list exactly the functions of {HEADER.name}:")
            for problem in problems:
                print("  " + problem)
        else:
            print(f"{path.name} lists exactly the {len(required)} functions of "
                  f"{HEADER.name}")
    return status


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
    exported = {n[offset:] for n in names if n not in ignored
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
    if sys.argv[1:] == ["--lists"]:
        sys.exit(check_lists())
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1], sys.argv[2]))
