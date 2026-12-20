#!/usr/bin/env bash
set -euo pipefail
root=/moosefs/salehi/CRISPRapido_sxgc/experiments/movi_adapter_001
movi=/moosefs/salehi/CRISPRapido_sxgc/movi
out="$root/poc/poc_movi_dist_bin"
CXX=${CXX:-/home/salehi/.guix-profile/bin/g++}
SRC="$movi/src"
INC="$movi/include"
HTS=/gnu/store/fywdr2kbiwir5x1bzm80wh0famx936dn-htslib-1.16
FLAGS="-DMODE=6 -DCOLOR_MODE=0 -O2 -std=c++20 -I$INC -I$root/hostinc -I$movi/build/_deps/hclust-src -I$movi/build/_deps/sdsl-src/include -I$HTS/include"
SRCS="$SRC/move_structure.cpp $SRC/move_structure_build.cpp \
      $SRC/move_structure_io.cpp $SRC/move_structure_query.cpp \
      $SRC/move_structure_search.cpp $SRC/move_structure_color.cpp \
      $SRC/move_row.cpp $SRC/move_row_colored.cpp \
      $SRC/commons.cpp $SRC/utils.cpp"
echo "[poc_movi_dist] compiling..."
$CXX $FLAGS "$root/poc/poc_movi_dist.cpp" $SRCS \
    "$movi/build/_deps/sdsl-build/lib/libsdsl.a" \
    "$movi/build/_deps/zlib-build/libz.a" "$movi/build/libhclust.a" \
    -L$HTS/lib -lhts -lpthread -o "$out" \
    -Wl,-rpath,$HTS/lib
echo "[poc_movi_dist] built $out"
