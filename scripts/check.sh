#!/usr/bin/env bash
# Builds and tests four configurations at the same time, each in its own directory under
# build/check/:
#   gf-debug-refblas   gfortran, debug, reference BLAS, bounds checking, examples,
#                      DASKR_STRICT=1
#   gf-release         gfortran, release, default BLAS
#   flang-debug-refblas  flang, debug, reference BLAS, examples
#   gf-shared          gfortran, debug, reference BLAS, shared library (tests the export list)
# Run it from anywhere. It prints a short summary, and the end of the log of what failed.
# The exit status is nonzero if any configuration failed.
#
# Usage: scripts/check.sh [-j N]    (N = parallel jobs per configuration, default 2)
set -uo pipefail

jobs=2
if [[ "${1:-}" == "-j" ]]; then jobs="${2:?missing number}"; fi

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$HOME/.local/share/mamba/envs/fortran/bin:$PATH"
out="$root/build/check"
mkdir -p "$out"

# name | compiler | buildtype | blas | extra meson options | strict | examples
configs=(
   "gf-debug-refblas|gfortran|debug|refblas|-Dbuild_examples=true -Dfortran_args=-fcheck=bounds|1"
   "gf-release|gfortran|release|auto||0"
   "flang-debug-refblas|flang|debug|refblas|-Dbuild_examples=true|0"
   "gf-shared|gfortran|debug|refblas|-Dbuild_shared=true|0"
)

run_config() {
   local name="$1" compiler="$2" btype="$3" blas="$4" extra="$5" strict="$6"
   local dir="$out/$name" log="$out/$name.log"
   local t0=$SECONDS
   {
      set -e
      if [[ ! -f "$dir/build.ninja" ]]; then
         args=(--buildtype="$btype" -Dblas_option="$blas" -Dbuild_tests=true)
         # shellcheck disable=SC2206
         [[ -n "$extra" ]] && args+=($extra)
         if [[ "$compiler" == "flang" ]]; then
            mkdir -p "$out"
            printf "[binaries]\nc = 'clang'\nfortran = 'flang'\n" > "$out/$name.ini"
            args+=(--native-file "$out/$name.ini")
         fi
         meson setup "$dir" "$root" "${args[@]}"
      fi
      ninja -C "$dir" -j "$jobs"
      set +e
      DASKR_STRICT="$strict" meson test -C "$dir" --no-rebuild --num-processes "$jobs" \
         --print-errorlogs
   } > "$log" 2>&1
   echo $? > "$out/$name.status"
   echo $((SECONDS - t0)) > "$out/$name.time"
}

start=$SECONDS
pids=()
for c in "${configs[@]}"; do
   IFS='|' read -r name compiler btype blas extra strict <<< "$c"
   rm -f "$out/$name.status"
   run_config "$name" "$compiler" "$btype" "$blas" "$extra" "$strict" &
   pids+=($!)
done
wait "${pids[@]}"

failed=0
echo
for c in "${configs[@]}"; do
   IFS='|' read -r name _ <<< "$c"
   status="$(cat "$out/$name.status" 2>/dev/null || echo 99)"
   secs="$(cat "$out/$name.time" 2>/dev/null || echo ?)"
   summary="$(grep -E '^(Ok|Fail|Timeout|Expected Fail|Unexpected Pass):' "$out/$name.log" \
              | tr -s ' ' | paste -sd' ' -)"
   if [[ "$status" == 0 ]]; then
      printf '%-22s OK    %4ss  %s\n' "$name" "$secs" "$summary"
   else
      printf '%-22s FAIL  %4ss  %s\n' "$name" "$secs" "$summary"
      failed=1
   fi
done

for c in "${configs[@]}"; do
   IFS='|' read -r name _ <<< "$c"
   status="$(cat "$out/$name.status" 2>/dev/null || echo 99)"
   if [[ "$status" != 0 ]]; then
      echo
      echo "=== $name (log: build/check/$name.log)"
      if grep -q '^Ok:' "$out/$name.log"; then
         echo "failed tests:"
         grep -E '^ *[0-9]+/[0-9]+ .* (FAIL|TIMEOUT|ERROR) ' "$out/$name.log" \
            | sed -E 's/^ *[0-9]+\/[0-9]+ +//; s/ +(FAIL|TIMEOUT|ERROR).*/ \1/' | sort -u
         echo "first differences:"
         grep -E '^FAIL ' "$out/$name.log" | sort -u | head -10
      else
         tail -n 30 "$out/$name.log"
      fi
   fi
done

echo
echo "total time: $((SECONDS - start)) s"
exit $failed
