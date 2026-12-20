#!/usr/bin/env bash
# Generates test/reference/*.txt with the ORIGINAL solver (original/), built with gfortran,
# no optimization, and the reference BLAS. Usage: scripts/make_reference.sh [case ...]
# The data are committed; run this only when a case is added or changed.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$HOME/.local/share/mamba/envs/fortran/bin:$PATH"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

legacy=(-g -O0 -std=legacy -w -fallow-argument-mismatch)
(
   cd "$tmp"
   gfortran "${legacy[@]}" -c "$root"/external/blas/{daxpy,dcopy,ddot,dscal,idamax}.f
   gfortran -g -O0 -w -c "$root"/external/blas/dnrm2.f90
   gfortran "${legacy[@]}" -c "$root"/original/solver/{ddaskr,daux,dlinpk}.f
   gfortran "${legacy[@]}" -c "$root"/original/preconds/{dbanpre,dilupre,drbdpre,drbgpre,dsparsk}.f
   gfortran -g -O0 -c "$root"/src/daskr_kinds.f90 "$root"/test/reference_cases.f90 \
      "$root"/scripts/make_reference.f90
   # external/blas first: it replaces the copies of the BLAS routines in dlinpk.f
   gfortran -g -O0 -Wl,--allow-multiple-definition -o make_reference \
      daxpy.o dcopy.o ddot.o dscal.o idamax.o dnrm2.o \
      $(ls ./*.o | grep -v -E '/(daxpy|dcopy|ddot|dscal|idamax|dnrm2)\.o$')
)

mkdir -p "$root/test/reference"
"$tmp/make_reference" --list > "$root/test/reference/cases.txt"
# One process per case: the original code keeps data between calls, and a case must not
# depend on the ones that ran before it.
if (( $# > 0 )); then cases=("$@"); else mapfile -t cases < "$root/test/reference/cases.txt"; fi
for c in "${cases[@]}"; do
   "$tmp/make_reference" "$root/test/reference" "$c" >> "$tmp/log.txt" 2>&1 || {
      cat "$tmp/log.txt"; exit 1; }
done
echo "generated ${#cases[@]} cases in test/reference"
