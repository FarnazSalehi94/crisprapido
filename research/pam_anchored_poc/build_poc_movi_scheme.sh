#!/usr/bin/env bash
# Build poc_movi: the PAM DFS over Movi's move structure (MODE=6,
# regular-thresholds). Compiles the needed Movi sources directly into the
# binary (Movi is not designed as a library; same vendoring pattern as sxlib).
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)          # experiments/movi_adapter_001
movi=/moosefs/salehi/CRISPRapido_sxgc/movi
out="$root/poc/poc_movi_scheme_bin"
CXX=${CXX:-/home/salehi/.guix-profile/bin/g++}
SRC="$movi/src"
INC="$movi/include"
FLAGS="-DMODE=6 -DCOLOR_MODE=0 -O2 -std=c++20 -I$INC -I$root/hostinc -I$movi/build/_deps/hclust-src -I$movi/build/_deps/sdsl-src/include"
# Sources needed at query time (+ io/build/query/search/row units of
# MoveStructure). Not included: movi.cpp, movi_launcher.cpp, movi_parser.cpp,
# classifier.cpp, emperical_null_database.cpp, read_processor.cpp,
# batch_loader.cpp, mem_finder.cpp, sequitur.cpp (query/classification paths
# we do not use; excluded to keep the link surface small).
SRCS="$SRC/move_structure.cpp $SRC/move_structure_build.cpp \
      $SRC/move_structure_io.cpp $SRC/move_structure_query.cpp \
      $SRC/move_structure_search.cpp $SRC/move_structure_color.cpp \
      $SRC/move_row.cpp $SRC/move_row_colored.cpp \
      $SRC/commons.cpp $SRC/utils.cpp"
mkdir -p "$root/poc"
echo "[poc_movi_scheme] compiling..."
$CXX $FLAGS "$root/poc/poc_movi_scheme.cpp" $SRCS \
    "$movi/build/_deps/sdsl-build/lib/libsdsl.a" \
    "$movi/build/_deps/zlib-build/libz.a" "$movi/build/libhclust.a" -lpthread -o "$out"
echo "[poc_movi_scheme] built $out"
