#!/usr/bin/env bash
# Build the deterministic mini-MD harness against a Colvars source tree that contains
# colvarbias_fk (e.g. upstream e5cddcf + fk-eabf-colvars.patch; e552ada also works).
# Usage: build.sh <colvars-repo-root> [output-binary]
# The library is built from a private copy of the sources: make would reuse objects already
# in the tree, which may be C++11 builds (the make -C src default) and fail to link with the
# C++17 harness.
set -euo pipefail
ROOT=$(cd "$1" && pwd); OUT=${2:-$(cd "$(dirname "$0")" && pwd)/fkmd}
HERE=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d "${TMPDIR:-/tmp}/fkmd-build.XXXXXX"); trap 'rm -rf "$TMP"' EXIT
cp -r "$ROOT/src" "$TMP/"
rm -f "$TMP"/src/*.o "$TMP"/src/*.a "$TMP/src/Makefile.deps"
if [ -d "$ROOT/lepton" ]; then cp -r "$ROOT/lepton" "$TMP/"; find "$TMP/lepton" -name '*.o' -delete; fi
make -C "$TMP/src" -j"$(nproc)" libcolvars.a CXXFLAGS="-std=c++17 -O2 -fPIC -Wall"
g++ -std=c++17 -O2 -I"$ROOT/src" "$HERE/fkmd.cpp" "$TMP/src/libcolvars.a" -o "$OUT"
# fkprobe calls colvarbias_fk's private evaluation code, so access checking is off for it.
g++ -std=c++17 -O2 -fno-access-control -I"$ROOT/src" -I"$HERE" "$HERE/fkprobe.cpp" "$TMP/src/libcolvars.a" -o "$(dirname "$OUT")/fkprobe"
echo "built $OUT and $(dirname "$OUT")/fkprobe"
