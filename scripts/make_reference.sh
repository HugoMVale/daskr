#!/usr/bin/env bash
# Generates the data of the tests with the ORIGINAL solver (original/), built with gfortran, no
# optimization, and its own BLAS routines (dlinpk.f), except `ddot`, `dnrm2` and the norm
# `ddwnrm`: these use the sums of the library (see reference_sums.f90). The banded and ILU preconditioners have the
# finite-difference increment of the library (see preconditioners_with_increment.py).
#   test/reference/*.txt    the cases of test/reference_cases.f90
#   test/*_expected.txt     the calls of test_api, test_preconditioners and test_krylov_solver
# Usage: scripts/make_reference.sh [case ...]   (with cases: only these of test/reference)
# The data are committed; run this only when a case is added or changed. It needs python3 and,
# without cases, meson.
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$HOME/.local/share/mamba/envs/fortran/bin:$PATH"

tmp="$(mktemp -d)"
log="$tmp/log.txt"
trap 'if (( $? )); then cat "$log"; fi; rm -rf "$tmp"' EXIT
touch "$log"

legacy=(-g -O0 -std=legacy -w -fallow-argument-mismatch)
(
   cd "$tmp"
   gfortran -g -O0 -c "$root"/src/{daskr_kinds,daskr_vector,daskr_norms}.f90 \
      "$root"/scripts/reference_sums.f90
   for f in dlinpk ddaskr; do
      python3 -I "$root/scripts/without_sums.py" "$root/original/solver/$f.f" $f.f
   done
   gfortran "${legacy[@]}" -c "$root"/original/solver/daux.f {dlinpk,ddaskr}.f
   python3 -I "$root/scripts/preconditioners_with_increment.py" "$root/original/preconds" .
   gfortran "${legacy[@]}" -c {dbanpre,dilupre}.f \
      "$root"/original/preconds/{drbdpre,drbgpre,dsparsk}.f
   gfortran -g -O0 -c "$root"/test/reference_cases.f90 \
      "$root"/scripts/make_reference.f90
   gfortran -g -O0 -o make_reference ./*.o
)

mkdir -p "$root/test/reference"
"$tmp/make_reference" --list > "$root/test/reference/cases.txt"
# One process per case: the original code keeps data between calls, and a case must not
# depend on the ones that ran before it.
if (( $# > 0 )); then cases=("$@"); else mapfile -t cases < "$root/test/reference/cases.txt"; fi
for c in "${cases[@]}"; do
   "$tmp/make_reference" "$root/test/reference" "$c" >> "$log" 2>&1
done
echo "generated ${#cases[@]} cases in test/reference"
if (( $# > 0 )); then exit; fi

# These tests solve each problem with the library, and compare it with expected results that a
# module reads. Here, scripts/original_*.f90 have the same module, but call the original code and
# write what it returns. So each test must pass, bit by bit.
# (`XERRWD` prints the messages of DASKR: that of original_messages.f90 keeps their number instead.)
(
   cd "$tmp"
   mkdir expected
   meson setup library "$root" --buildtype=debug
   meson compile -C library
   gfortran "${legacy[@]}" -cpp -DXERRWD=XERRWO -c "$root"/original/solver/daux.f \
      -o expected/daux.o
   gfortran -g -O0 -c "$root"/scripts/original_messages.f90 -o expected/messages.o
   # name of the test | its other modules | the module with the original code
   for t in "api|api_options api_problems|original_api" \
      "preconditioners|preconditioner_calls preconditioner_problems|original_preconditioners" \
      "krylov_solver|krylov_problem|original_krylov"; do
      IFS='|' read -r name modules original <<< "$t"
      mkdir "expected/$name"
      sources=("$root/test/test_utils.f90")
      for m in $modules; do sources+=("$root/test/$m.f90"); done
      sources+=("$root/scripts/$original.f90" "$root/test/test_$name.f90")
      gfortran -g -O0 -Ilibrary/libdaskr.a.p -J"expected/$name" -o "expected/test_$name" \
         "${sources[@]}" expected/*.o reference_sums.o dlinpk.o ddaskr.o \
         d{banpre,ilupre,rbdpre,rbgpre,sparsk}.o library/libdaskr.a
   done
) > "$log" 2>&1
for t in api preconditioners krylov_solver; do
   data="${t%_solver}_expected.txt"
   DASKR_STRICT=1 DASKR_EXPECTED="$tmp/$data" "$tmp/expected/test_$t" > "$log" 2>&1
   mv "$tmp/$data" "$root/test/$data"
done
echo "generated test/{api,preconditioners,krylov}_expected.txt"
