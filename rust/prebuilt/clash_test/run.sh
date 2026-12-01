#!/usr/bin/env bash
# Usage: run.sh <merged library> [additional flags for finding TBB]
set -euo pipefail
library="$1"; shift
dir="$(cd "$(dirname "$0")" && pwd)"
out="$(mktemp -d)"
trap 'rm -r "$out"' EXIT

# there must be no visible symbols in addition to the C interface
if nm -g "$library" 2>/dev/null | awk 'NF == 3 && $2 != "U" { print $3 }' | grep -vE '^_?mt_kahypar_'; then
  echo "ERROR: the library contains visible symbols that are not part of the C interface"; exit 1
fi

cxx="${CXX:-c++} -std=c++20 -O1"
$cxx "$@" -c "$dir/other.cpp" -o "$out/other.o"
$cxx -DMT_KAHYPAR_BUILD_STATIC -I "$dir/../../../include" -c "$dir/main.cpp" -o "$out/main.o"
# whether a clash becomes apparent might depend on the order
for order in "$out/other.o $out/main.o $library" "$out/main.o $library $out/other.o"; do
  $cxx $order "$@" -ltbb -ltbbmalloc -o "$out/test"
  "$out/test"
done
