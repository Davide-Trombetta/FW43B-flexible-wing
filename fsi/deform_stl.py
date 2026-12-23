#!/usr/bin/env python3
"""
deform_stl.py - build the DEFORMED CFD geometry from the structural result (one-way -> second CFD run).

The nodal displacements of the structural model are interpolated (radial basis functions) onto the
vertices of the CFD STL; only the rear-wing regions are moved, every other region (car body, tyres...)
is copied unchanged. Region names are kept, so snappyHexMesh and all the scripts work as before.

Displacements: a text/CSV file with columns  X Y Z UX UY UZ  (metres), one row per node, as written by
ansys_disp_table.py from the Ansys Mechanical exports (--table; header lines and separators , ; tab accepted).

Usage
  python3 deform_stl.py FW43B_rearWing.stl FW43B_rearWing_deformed.stl --table wing_disp.csv
  python3 deform_stl.py FW43B.stl FW43B_deformed.stl --table wing_disp.csv            # full car, only wing moved
  --scale S multiplies the displacements: S = (V/Vref)^2 gives the deformation at another speed (linear
  structure); a large S (e.g. 20) is only for VISUALISING the deformation, never for a CFD run.
"""
import argparse, gzip, os, re, sys
import numpy as np
from scipy.interpolate import RBFInterpolator
from scipy.spatial import cKDTree

def read_multisolid_stl(path):
    op = gzip.open if path.endswith(".gz") else open
    solids, name, tri = [], None, []
    with op(path, "rt") as f:
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "solid": name = t[1] if len(t) > 1 else "solid"; tri = []
            elif t[0] == "vertex": tri.append([float(t[1]), float(t[2]), float(t[3])])
            elif t[0] == "endsolid": solids.append((name, np.array(tri).reshape(-1, 3, 3)))
    if not solids: raise ValueError("ASCII multi-solid STL expected (solid ... endsolid)")
    return solids

def write_multisolid_stl(path, solids):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt") as o:
        for name, T in solids:
            n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]); n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-30)
            o.write(f"solid {name}\n")
            o.write("".join("  facet normal %.6e %.6e %.6e\n    outer loop\n      vertex %.7f %.7f %.7f\n      vertex %.7f %.7f %.7f\n"
                            "      vertex %.7f %.7f %.7f\n    endloop\n  endfacet\n" % (*n[i], *T[i, 0], *T[i, 1], *T[i, 2]) for i in range(len(T))))
            o.write(f"endsolid {name}\n")

def read_inp_nodes(path):
    txt = open(path).read(); nodes = {}
    for blk in re.finditer(r"\*NODE[^\n]*\n(.*?)(?=\n\*)", txt, re.S | re.I):
        for l in blk.group(1).splitlines():
            if l.strip(): a = l.split(","); nodes[int(a[0])] = [float(v) for v in a[1:4]]
    return nodes

def read_frd_disp(path):
    """Last DISP block of a CalculiX .frd (ASCII). With OUTPUT=3D the expanded nodes are included too."""
    blocks, cur, mode = [], None, None
    for l in open(path):
        if l.startswith(" -4  DISP"): cur, mode = {}, "d"; continue
        if mode == "d":
            if l.startswith(" -3"): blocks.append(cur); mode = None; continue
            if l.startswith(" -1"): cur[int(l[3:13])] = [float(l[13 + 12 * i:25 + 12 * i]) for i in range(3)]
    if not blocks: raise ValueError("no DISP block in " + path)
    return blocks[-1]

def read_dat_disp(path):
    """Shell-node displacements printed by '*NODE PRINT, NSET=NALL / U' in the CalculiX .dat (last block)."""
    txt = open(path).read()
    blocks = re.findall(r"displacements \(vx,vy,vz\) for set NALL and time[^\n]*\n\s*\n((?:\s*\d+\s+[-+0-9.E]+\s+[-+0-9.E]+\s+[-+0-9.E]+\s*\n)+)", txt)
    if not blocks: return None
    out = {}
    for l in blocks[-1].strip().splitlines():
        a = l.split(); out[int(a[0])] = [float(a[1]), float(a[2]), float(a[3])]
    return out

def read_frd_coords(path):
    nodes, mode = {}, False
    for l in open(path):
        if l.startswith("    2C"): mode = True; continue
        if mode:
            if l.startswith(" -3"): break
            if l.startswith(" -1"): nodes[int(l[3:13])] = [float(l[13 + 12 * i:25 + 12 * i]) for i in range(3)]
    return nodes

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stl_in"); ap.add_argument("stl_out")
    ap.add_argument("--frd", help=argparse.SUPPRESS); ap.add_argument("--mesh", help=argparse.SUPPRESS)
    ap.add_argument("--table", help="text file with X Y Z UX UY UZ per node")
    ap.add_argument("--regions", default="rearWing_", help="move only solids whose name contains this (default rearWing_)")
    ap.add_argument("--scale", type=float, default=1.0, help="multiply the displacements: (V/Vref)^2 for another speed; large values only for pictures")
    ap.add_argument("--fixed", default="rearWing_mount",
                    help="solids whose name contains this stay in place (default rearWing_mount: bolted to the gearbox)")
    ap.add_argument("--neighbors", type=int, default=60)
    a = ap.parse_args()

    if a.table:
        rows = [re.split(r"[,\s;]+", l.strip()) for l in open(a.table) if l.strip()]
        D = np.array([r[:6] for r in rows if len(r) >= 6 and all(re.fullmatch(r"[-+0-9.eE]+", v) for v in r[:6])], float)
        P, U = D[:, :3], D[:, 3:6]
    elif a.frd:
        dat = a.frd[:-4] + ".dat" if a.frd.endswith(".frd") else None
        disp = read_dat_disp(dat) if (dat and os.path.exists(dat) and a.mesh) else None
        if disp: print("using the shell-node displacements from", os.path.basename(dat))
        else:
            disp = read_frd_disp(a.frd)
            print("WARNING: no NALL displacements in the .dat - using the .frd (expanded nodes, less accurate at thin trailing edges)")
        coords = read_inp_nodes(a.mesh) if a.mesh else {}
        ids = [i for i in coords if i in disp]                     # shell (reference-surface) nodes
        if len(ids) < 0.5 * max(len(coords), 1):                   # OUTPUT=3D: only the expanded nodes are in the .frd
            coords = read_frd_coords(a.frd); ids = [i for i in coords if i in disp]
            print("using the expanded 3D nodes stored in the .frd (OUTPUT=3D)")
        P = np.array([coords[i] for i in ids]); U = np.array([disp[i] for i in ids])
    else:
        ap.error("give --table (from ansys_disp_table.py)")
    # merge coincident nodes (shell expansion / knots create duplicates) -> averaged displacement
    key = np.round(P / 1e-5).astype(np.int64)
    uk, inv = np.unique(key, axis=0, return_inverse=True); inv = inv.ravel()
    cnt = np.bincount(inv).astype(float)
    P = np.stack([np.bincount(inv, P[:, k]) / cnt for k in range(3)], 1)
    U = np.stack([np.bincount(inv, U[:, k]) / cnt for k in range(3)], 1)
    print(f"structural nodes: {len(P)},  max |u| = {np.linalg.norm(U, axis=1).max()*1e3:.2f} mm")

    rbf = RBFInterpolator(P, U, kernel="thin_plate_spline", neighbors=min(a.neighbors, len(P)), smoothing=0.0)
    tree = cKDTree(P)
    out = []
    for name, T in read_multisolid_stl(a.stl_in):
        if a.fixed and a.fixed in name:
            print(f"  {name:28s} fixed (attachment to the gearbox, not in the FE model)")
            out.append((name, T))
        elif a.regions in name:
            V, inv = np.unique(T.reshape(-1, 3), axis=0, return_inverse=True)
            dV = rbf(V)
            d, _ = tree.query(V)
            far = d > 0.02            # parts not in the FE model: they follow the nearby structure
            very_far = d > 0.10       # > 10 cm: not part of the wing at all -> left in place
            if very_far.any(): dV[very_far] = 0.0
            T2 = (V + a.scale * dV)[inv.ravel()].reshape(T.shape)
            m = np.linalg.norm(dV, axis=1)
            print(f"  {name:28s} moved: max {m.max()*1e3:7.2f} mm, mean {m.mean()*1e3:6.2f} mm"
                  + (f"   ({far.sum()} vertices not in the FE model: displacement extrapolated from the nearby structure)" if far.any() else ""))
            out.append((name, T2))
        else:
            out.append((name, T)); print(f"  {name:28s} unchanged")
    write_multisolid_stl(a.stl_out, out)
    print(f"written {a.stl_out}" + (f"   (displacements x{a.scale:g})" if a.scale != 1 else ""))

if __name__ == "__main__":
    main()
