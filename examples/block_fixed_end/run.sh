#!/bin/bash
# Run the 6x6x6 fixed-end block example.
#
# This simulates a 343-vertex tetrahedral block (6x6x6 cells, spacing=0.2)
# with one face fixed via Dirichlet BC, falling under gravity.
# Used for benchmarking against the rtr2 IPC implementation.
#
# Usage:
#   cd <IPC repo root>
#   ./examples/block_fixed_end/run.sh [num_frames]
#
# Output is written to output/block_fixed_end/

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
NUM_FRAMES="${1:-100}"

IPC_BIN="$REPO_ROOT/build/IPC_bin"
if [ ! -x "$IPC_BIN" ]; then
    echo "Error: IPC_bin not found. Run build_local.sh first."
    exit 1
fi

# Generate the mesh if it doesn't exist
MESH_PATH="$REPO_ROOT/input/tetMeshes/block_6x6x6.msh"
if [ ! -f "$MESH_PATH" ]; then
    echo "Generating 6x6x6 tet block mesh..."
    python3 "$REPO_ROOT/tools/generate_tet_block.py" \
        --nx 6 --ny 6 --nz 6 --spacing 0.2 \
        -o "$MESH_PATH"
fi

OUTPUT_DIR="$REPO_ROOT/output/block_fixed_end"
rm -rf "$OUTPUT_DIR"

echo "Running fixed-end block example (343 verts, 1296 tets, dt=0.01)..."
echo "Output: $OUTPUT_DIR"
echo ""

cd "$REPO_ROOT"
time "$IPC_BIN" 100 \
    "$SCRIPT_DIR/block_fixed_end.txt" \
    -o "$OUTPUT_DIR" \
    --noPBar \
    --log 2

echo ""
echo "Done. Results in $OUTPUT_DIR"

# Print per-timestep timing summary
if [ -f "$OUTPUT_DIR/log.txt" ]; then
    LINES=$(wc -l < "$OUTPUT_DIR/log.txt")
    echo "Log: $LINES lines written to $OUTPUT_DIR/log.txt"
fi
