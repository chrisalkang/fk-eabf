#!/bin/bash
# Build czar_integrate and the PLUMED module forcekernel.so.
#
#   ./build.sh                                   outputs in ./build
#   PLUMED=/path/to/bin/plumed BUILD_DIR=out CXX=g++ CXXFLAGS=... ./build.sh
#
# Build forcekernel.so with the PLUMED installation that will run the MD: PATH, LD_LIBRARY_PATH and
# PLUMED_KERNEL should all point at it, or the module fails to load (undefined symbols).
# Without plumed, only czar_integrate is built.  PLUMED 2.9's mklib ignores PLUMED_MKLIB_CFLAGS and
# compiles with the flags PLUMED itself was configured with (C++11; OpenMP only if PLUMED has it).
set -e
REPO=$(cd "$(dirname "$0")" && pwd)
PLUMED=${PLUMED:-plumed}
CXX=${CXX:-g++}
BUILD_DIR=${BUILD_DIR:-$REPO/build}
mkdir -p "$BUILD_DIR"
BUILD_DIR=$(cd "$BUILD_DIR" && pwd)

hash16() { if command -v sha256sum > /dev/null; then sha256sum "$1"; else shasum -a 256 "$1"; fi | cut -c1-16; }

# czar_integrate: no PLUMED dependency.  The build ID is the source hash, so every log records which
# source produced a free energy.
echo "Building czar_integrate ..."
CZAR_ID="sha256:$(hash16 "$REPO/src/czar_integrate.cpp")"
"$CXX" -O3 -fopenmp ${CXXFLAGS:-} -DCZAR_BUILD_ID="\"$CZAR_ID\"" \
       -o "$BUILD_DIR/czar_integrate" "$REPO/src/czar_integrate.cpp" -lm

if command -v "$PLUMED" > /dev/null; then
  PREFIX=$(cd "$(dirname "$(command -v "$PLUMED")")/.." && pwd)
  if [[ -n "${PLUMED_KERNEL:-}" && "$PLUMED_KERNEL" != "$PREFIX"/* ]]; then
    echo "WARNING: PLUMED_KERNEL=$PLUMED_KERNEL is not under $PREFIX (the plumed used here);"
    echo "         the module may be built for, and only load under, a different PLUMED version."
  fi
  echo "Building forcekernel.so with $(command -v "$PLUMED") ..."
  [[ "$BUILD_DIR" -ef "$REPO/src" ]] || cp "$REPO/src/forcekernel.cpp" "$BUILD_DIR/"
  ( cd "$BUILD_DIR" &&
    PLUMED_MKLIB_CFLAGS="${PLUMED_MKLIB_CFLAGS:--O3 -fopenmp}" \
    PLUMED_MKLIB_LDFLAGS="${PLUMED_MKLIB_LDFLAGS:--fopenmp}" \
      "$PLUMED" mklib forcekernel.cpp && rm -f forcekernel.o )
else
  echo "plumed not found ($PLUMED): forcekernel.so not built.  Set PLUMED=/path/to/bin/plumed."
fi
echo "Done: $BUILD_DIR"
ls -la "$BUILD_DIR"/czar_integrate "$BUILD_DIR"/forcekernel.so 2> /dev/null || true
