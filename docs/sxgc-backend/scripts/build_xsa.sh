#!/usr/bin/env bash
# Only builds the archived source beneath this experiment directory.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")" && pwd)
cpu=$(python3 -c 'import os; print(min(os.sched_getaffinity(0)))')
time_bin=$(type -P time)
log="$root/logs/build-$(date -u +%Y%m%dT%H%M%S)-$$"
export CARGO_TARGET_DIR="$root/target"
export TMPDIR="$root/tmp"
export BUILD_JOBS=1 CARGO_BUILD_JOBS=1 CMAKE_BUILD_PARALLEL_LEVEL=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# One consistent Guix GCC 13 toolchain for native stages, Rust linking and cc crates.
export CC=/home/salehi/.guix-profile/bin/gcc
export CXX=/home/salehi/.guix-profile/bin/g++
# Match Rust-produced executables to the Guix libc used by the native compiler.
loader=$(readlink -f "$(gcc -print-file-name=ld-linux-x86-64.so.2)")
libc_dir=$(dirname "$loader")
gcc_lib_dir=$(dirname "$(readlink -f "$(gcc -print-file-name=libstdc++.so)")")
export RUSTFLAGS="-C linker=$CXX -C link-arg=-Wl,--dynamic-linker=$loader -C link-arg=-Wl,-rpath,$libc_dir:$gcc_lib_dir:/usr/lib/x86_64-linux-gnu -C linker-features=-lld"
# The whole native bundle needs <linux/limits.h> (the Guix profile lacks the
# kernel UAPI headers), and pfp_rows needs OpenSSL headers; the Guix profile
# has neither. Provide them through the include-path env vars, which both
# direct gcc/g++ invocations in the bundled scripts and cc-rs honor. Guix dirs
# stay FIRST so the Guix glibc headers always win; hostinc holds a COPY of the
# one needed UAPI header (/usr/include/linux/stddef.h would otherwise shadow
# GCC's own stddef.h); /usr/include comes last, only to supply openssl/evp.h.
# The -I flags additionally reach cmake and cc-rs.
export CFLAGS="${CFLAGS:-} -I$root/hostinc -fPIC"
export CXXFLAGS="${CXXFLAGS:-} -I$root/hostinc -fPIC"
export C_INCLUDE_PATH="/home/salehi/.guix-profile/include:$root/hostinc:/usr/include:/usr/include/x86_64-linux-gnu"
export CPLUS_INCLUDE_PATH="/home/salehi/.guix-profile/include/c++:/home/salehi/.guix-profile/include:$root/hostinc:/usr/include:/usr/include/x86_64-linux-gnu"
export LIBRARY_PATH="${LIBRARY_PATH:-}:/usr/lib/x86_64-linux-gnu"
# Proc-macro dylibs linked against the Guix libc must be dlopen'ed by a rustc
# process running under the SAME libc, so wrap rustc with the Guix loader.
export RUSTC="$root/rustc-guix"
cat > "$root/rustc-guix" <<EOF
#!/bin/sh
exec '$loader' --library-path '$libc_dir:$gcc_lib_dir:/lib/x86_64-linux-gnu:/usr/lib/x86_64-linux-gnu' \
  /home/salehi/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin/rustc "\$@"
EOF
chmod +x "$root/rustc-guix"
export XDG_CACHE_HOME="$root/cache"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME" "$root/logs"
# Do not inherit developer overrides for the native bundle.
unset XSA_TOOLS XSA_BUILD_QUALIFIERS
set +e
"$time_bin" -v -o "$log.time" \
  timeout --signal=TERM --kill-after=15s 480s \
  prlimit --as=4294967296 -- \
  taskset -c "$cpu" nice -n 19 \
  cargo +stable build --release --locked --offline -j 1 \
    --manifest-path "$root/source/xsa/Cargo.toml" --package xsa \
  > "$log.stdout" 2> "$log.stderr"
status=$?
printf '%s\n' "$status" > "$log.exit"
printf 'log_prefix=%s\nexit=%s\n' "$log" "$status"
exit "$status"
