#!/usr/bin/env bash
# Builds the sxlib wrapper (C ABI) inside the experiment directory only.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")" && pwd)   # experiments/sxgc_adapter_001
log="$root/logs/sxlib-build-$(date -u +%Y%m%dT%H%M%S)-$$"
export CARGO_TARGET_DIR="$root/libtarget"
export TMPDIR="$root/tmp"
export BUILD_JOBS=1 CARGO_BUILD_JOBS=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CC=/home/salehi/.guix-profile/bin/gcc
export CXX=/home/salehi/.guix-profile/bin/g++
loader=$(readlink -f "$(gcc -print-file-name=ld-linux-x86-64.so.2)")
libc_dir=$(dirname "$loader")
gcc_lib_dir=$(dirname "$(readlink -f "$(gcc -print-file-name=libstdc++.so)")")
export RUSTFLAGS="-C linker=$CXX -C link-arg=-Wl,--dynamic-linker=$loader -C link-arg=-Wl,-rpath,$libc_dir:$gcc_lib_dir -C linker-features=-lld"
export RUSTC="$root/rustc-guix"
export XDG_CACHE_HOME="$root/cache"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME"
set +e
"$root/rustc-guix" --version >/dev/null 2>&1 || true
cargo +stable build --release --offline -j 1 \
  --manifest-path "$root/sxlib/Cargo.toml" \
  > "$log.stdout" 2> "$log.stderr"
status=$?
printf '%s\n' "$status" > "$log.exit"
printf 'log_prefix=%s\nexit=%s\n' "$log" "$status"
exit "$status"
