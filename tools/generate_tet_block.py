#!/usr/bin/env python3
"""Generate a regular tetrahedral block mesh in Gmsh 4.1 format.

Each axis-aligned cube is subdivided into 6 tetrahedra with guaranteed
positive orientation. The decomposition matches the one used by rtr2's
generate_tet_block() so that benchmarks are directly comparable.

Usage:
    python generate_tet_block.py [--nx 6] [--ny 6] [--nz 6] [--spacing 0.2] -o output.msh
"""
from __future__ import annotations

import argparse
import sys

import numpy as np


def generate_block(nx: int, ny: int, nz: int, spacing: float) -> tuple[np.ndarray, list[list[int]]]:
    """Return (vertices, tets) for an axis-aligned tet block at the origin."""
    verts = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                verts.append([i * spacing, j * spacing, k * spacing])
    verts = np.array(verts)

    def vidx(i: int, j: int, k: int) -> int:
        return k * (ny + 1) * (nx + 1) + j * (nx + 1) + i

    def orient(tet: list[int]) -> list[int]:
        X0 = verts[tet[0]]
        Dm = np.column_stack([verts[tet[1]] - X0, verts[tet[2]] - X0, verts[tet[3]] - X0])
        if np.linalg.det(Dm) < 0.0:
            tet[1], tet[2] = tet[2], tet[1]
        return tet

    tets: list[list[int]] = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                v000 = vidx(i, j, k)
                v100 = vidx(i + 1, j, k)
                v010 = vidx(i, j + 1, k)
                v110 = vidx(i + 1, j + 1, k)
                v001 = vidx(i, j, k + 1)
                v101 = vidx(i + 1, j, k + 1)
                v011 = vidx(i, j + 1, k + 1)
                v111 = vidx(i + 1, j + 1, k + 1)

                tets.append(orient([v000, v100, v110, v111]))
                tets.append(orient([v000, v100, v101, v111]))
                tets.append(orient([v000, v001, v101, v111]))
                tets.append(orient([v000, v001, v011, v111]))
                tets.append(orient([v000, v010, v110, v111]))
                tets.append(orient([v000, v010, v011, v111]))

    return verts, tets


def write_gmsh41(path: str, verts: np.ndarray, tets: list[list[int]]) -> None:
    """Write a Gmsh 4.1 ASCII mesh file."""
    nv = len(verts)
    nt = len(tets)
    with open(path, "w") as f:
        f.write("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
        # Nodes
        f.write("$Nodes\n")
        f.write(f"1 {nv} 1 {nv}\n")
        f.write(f"3 0 0 {nv}\n")
        for i in range(1, nv + 1):
            f.write(f"{i}\n")
        for v in verts:
            f.write(f"{v[0]:.16g} {v[1]:.16g} {v[2]:.16g}\n")
        f.write("$EndNodes\n")
        # Elements (type 4 = 4-node tet)
        f.write("$Elements\n")
        f.write(f"1 {nt} 1 {nt}\n")
        f.write(f"3 0 4 {nt}\n")
        for i, t in enumerate(tets):
            f.write(f"{i + 1} {t[0] + 1} {t[1] + 1} {t[2] + 1} {t[3] + 1}\n")
        f.write("$EndElements\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate a regular tet block mesh (Gmsh 4.1).")
    parser.add_argument("--nx", type=int, default=6, help="Cells along x (default: 6)")
    parser.add_argument("--ny", type=int, default=6, help="Cells along y (default: 6)")
    parser.add_argument("--nz", type=int, default=6, help="Cells along z (default: 6)")
    parser.add_argument("--spacing", type=float, default=0.2, help="Cell size (default: 0.2)")
    parser.add_argument("-o", "--output", required=True, help="Output .msh file path")
    args = parser.parse_args()

    verts, tets = generate_block(args.nx, args.ny, args.nz, args.spacing)
    write_gmsh41(args.output, verts, tets)
    print(f"Generated {len(verts)} vertices, {len(tets)} tets -> {args.output}")


if __name__ == "__main__":
    main()
