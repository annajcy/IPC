#!/bin/bash
# Build IPC on macOS (Apple Silicon) for local development.
# Usage: ./build_local.sh [Release|Debug]
#
# Prerequisites:
#   brew install boost
#
# This script disables OpenGL, AMGCL, and CHOLMOD to minimize dependencies,
# using Eigen's built-in sparse solver instead.

set -euo pipefail

BUILD_TYPE="${1:-Release}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BUILD_DIR="$SCRIPT_DIR/build"

BOOST_PREFIX="$(brew --prefix boost 2>/dev/null || echo "/opt/homebrew/opt/boost")"

mkdir -p "$BUILD_DIR"
cd "$BUILD_DIR"

cmake "$SCRIPT_DIR" \
    -DCMAKE_BUILD_TYPE="$BUILD_TYPE" \
    -DCMAKE_CXX_FLAGS="-I${BOOST_PREFIX}/include" \
    -DIPC_WITH_OPENGL=OFF \
    -DIPC_WITH_AMGCL=OFF \
    -DIPC_WITH_CHOLMOD=OFF \
    -DIPC_DEFAULT_LINSYSSOLVER=EIGEN \
    -DIPC_WITH_TESTS=OFF

make -j"$(sysctl -n hw.ncpu)"

echo ""
echo "Build complete: $BUILD_DIR/IPC_bin"
