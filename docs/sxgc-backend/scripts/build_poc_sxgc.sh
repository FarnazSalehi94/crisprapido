#!/usr/bin/env bash
# Builds poc_sxgc.cpp against libsxlib.so inside the experiment directory.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
CXX=${CXX:-/home/salehi/.guix-profile/bin/g++}
log="$root/logs/pocsxgc-build-$(date -u +%Y%m%dT%H%M%S)-$$"
loader=$(readlink -f "$(gcc -print-file-name=ld-linux-x86-64.so.2)")
libc_dir=$(dirname "$loader")
gcc_lib_dir=$(dirname "$(readlink -f "$(gcc -print-file-name=libstdc++.so)")")
set +e
"$CXX" -std=gnu++17 -O3 -mpopcnt \
  -I "$root/sxlib" \
  "$root/poc/poc_sxgc.cpp" \
  -L "$root/libtarget/release" -lsxlib \
  "-Wl,-rpath,$root/libtarget/release" \
  "-Wl,--dynamic-linker=$loader" \
  "-Wl,-rpath,$libc_dir:$gcc_lib_dir" \
  -lpthread \
  -o "$root/poc/poc_sxgc_bin" > "$log.stdout" 2> "$log.stderr"
status=$?
printf '%s\n' "$status" > "$log.exit"
printf 'log_prefix=%s\nexit=%s\n' "$log" "$status"
exit "$status"
