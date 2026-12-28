#!/usr/bin/env python3
"""
pointDisplacement.py -- [morphing] wall displacement of the CFD mesh from the
displacements of the Ansys shell model (one-way FSI, step 4 of the README).

Plain Python 3 (standard library only: no numpy, no scipy), so that it runs on
the cluster. Called by Allrun.morph; it can also be run by hand from the case
folder (cfd/rearWing or a copy of it):

    python3 tools/pointDisplacement.py -disp <wing_disp.csv> -fem <rw_shell_*_apdl.inp>
                                       [-far 0.02] [-case .]

Input
  wing_disp.csv   written by run_wing_apdl.inp (load step 2): one row per node
                  number, X, Y, Z, UX, UY, UZ [m], undeformed coordinates
  rw_shell_*.inp  the shell mesh of the same model (N and EN commands,
                  SHELL281): the elements, to interpolate inside them
  the CFD mesh    processor*/constant/polyMesh/{points,faces,boundary}, in ASCII
                  (Allrun.morph converts it with foamFormatConvert), or
                  constant/polyMesh if the case is not decomposed
Method
  The shell lies on the wing surface (it was meshed on the same STL), so every
  wall point of the CFD mesh is projected on the closest triangle of the shell
  and its displacement is interpolated linearly inside that triangle. Each
  SHELL281 element (6-node triangle, or 8-node quadrilateral) is split into
  linear triangles through its mid-side nodes, so that all the nodes are used.
  The closest triangle, not the closest node, is used: near the thin trailing
  edges the nodes of the opposite surface can be closer than those of the own
  surface, while the own surface is always the closest triangle.
  Search: a uniform grid of cells (5 mm) on the shell nodes; the candidate
  triangles are those around the nearest nodes.
  The patches of -fixed (default rearWing_mount: the mount block, which the
  shell model does not have, is the support) do not move, and so do the wall
  points farther than -far (default 20 mm) from the shell.
  Walls (default): the displacement of the wall points is u_shell below (the
  field of the near-wall correction), not the closest triangle alone: in the
  corners between two parts (flap and endplate) the closest triangle can be of
  one part for a wall point and the layer points above it get the mean of both,
  and the thin layer cells of the corner were inverted (-8 deg, mesh M). On a
  single part u_shell is the closest triangle of that part. -wallProject: the
  closest triangle (the old method).
Near-wall correction (-correct, after moveDynamicMesh)
  The Laplace equation of moveDynamicMesh moves the cells near the wall almost
  rigidly, but not exactly: with displacements of 10-20 mm the thin layer cells
  at the trailing edges (0.1-0.5 mm) can be inverted by a non-rigidity of a few
  per cent. So, after moveDynamicMesh, every mesh point closer than -blend
  (default 30 mm) to the shell is moved with the displacement of the shell
  itself, blended with the one of the Laplace equation:
      u = f u_shell + (1 - f) u_laplace,   f = (1 + cos(pi d / blend)) / 2
  (f = 1 on the wall, 0 at the distance blend). The prism layers move rigidly
  with the wall, the cells farther away keep the smooth Laplace solution, and
  between two parts of the wing (the slot between mainplane and flap, the
  corners with the endplates) u_shell changes smoothly from one part to the
  other: it is the inverse-distance mean of the closest point of each part
  (shell region: mainplane, flap, endplates, ...; the fixed walls count as a
  part with zero displacement):
      u_shell = sum_r u_r / d_r^2 / sum_r 1 / d_r^2
  Why: the Laplace solution is not rigid near thin edges. In a test (0 deg,
  coarse mesh, displacements up to 18 mm) the points 5 mm above the flap
  trailing edge moved 3-4 mm more than the edge, following the endplates, and
  295 cells were inverted; with this correction (blend 30 mm) none.
  Input: processor*/1/polyMesh/points (moved) and processor*/constant/polyMesh
  (original), both ASCII; output: processor*/1/polyMesh/points corrected.

Output
  processor*/0/pointDisplacement (or 0/pointDisplacement): fixedValue with the
  interpolated displacement on the wing patches (all wall patches except
  "ground"), zero on the other patches, constraint types (processor,
  symmetryPlane, empty...) on the constraint patches;
  constant/dynamicMeshDict: displacementLaplacian with a quadratic
  inverse-distance diffusivity from the wing patches;
  a summary on the screen (Allrun.morph: log.pointDisplacement).
"""
import argparse
import glob
import math
import os
import re
import sys
import time

CONSTRAINT = {'processor', 'processorCyclic', 'symmetryPlane', 'symmetry', 'empty',
              'wedge', 'cyclic', 'cyclicAMI', 'cyclicACMI', 'cyclicSlip',
              'nonuniformTransformCyclic'}
CELL = 0.005                     # grid cell of the node search [m]

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://www.openfoam.com
    \\\\  /    A nd           | Version:  v2306
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
"""


# ---------------------------------------------------------------- FEM model
def read_disp(path):
    """wing_disp.csv: row i = node i -> list of (x, y, z, ux, uy, uz)."""
    rows = []
    with open(path) as f:
        for line in f:
            s = line.replace(',', ' ').split()
            if len(s) == 6:
                rows.append(tuple(float(v) for v in s))
    if not rows:
        sys.exit(f'{path}: no rows with 6 values')
    return rows


def read_inp(path):
    """Nodes {id: (x, y, z)} and elements [(region, [8 node ids])] of the APDL mesh
    (region: the name of the last '! --- region NAME' comment)."""
    nodes, elems = {}, []
    region = 'SHELL'
    with open(path) as f:
        for line in f:
            if line.startswith('N,'):
                s = line.split('!')[0].split(',')
                nodes[int(s[1])] = (float(s[2]), float(s[3]), float(s[4]))
            elif line.startswith('EN,'):
                s = [v for v in line.split('!')[0].split(',')[1:] if v.strip()]
                elems.append((region, [int(v) for v in s[1:]]))
            elif line.startswith('! --- region'):
                region = line.split()[3].rstrip(':')
    if not elems:
        sys.exit(f'{path}: no EN commands')
    return nodes, elems


def sub_triangles(conn):
    """Linear triangles of a SHELL281 element through its mid-side nodes.
    Node order I J K L M N O P (M on IJ, N on JK, O on KL, P on LI);
    triangle: K = L (= O)."""
    if len(conn) < 8:                               # 4-node element (no mid-side)
        c = list(dict.fromkeys(conn[:4]))
        return [(c[0], c[1], c[2])] + ([(c[0], c[2], c[3])] if len(c) == 4 else [])
    i, j, k, l, m, n, o, p = conn[:8]
    if k == l:                                      # 6-node triangle
        return [(i, m, p), (m, j, n), (p, n, k), (m, n, p)]
    return [(i, m, p), (m, j, n), (n, k, o), (o, l, p), (m, n, o), (m, o, p)]


def closest_on_triangle(p, a, b, c):
    """Closest point of triangle abc to p: (squared distance, weights of a, b, c)
    (Ericson, Real-Time Collision Detection, 5.1.5)."""
    ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    ac = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
    ap = (p[0] - a[0], p[1] - a[1], p[2] - a[2])
    d1 = ab[0] * ap[0] + ab[1] * ap[1] + ab[2] * ap[2]
    d2 = ac[0] * ap[0] + ac[1] * ap[1] + ac[2] * ap[2]
    if d1 <= 0 and d2 <= 0:
        w = (1.0, 0.0, 0.0)
    else:
        bp = (p[0] - b[0], p[1] - b[1], p[2] - b[2])
        d3 = ab[0] * bp[0] + ab[1] * bp[1] + ab[2] * bp[2]
        d4 = ac[0] * bp[0] + ac[1] * bp[1] + ac[2] * bp[2]
        cp = (p[0] - c[0], p[1] - c[1], p[2] - c[2])
        d5 = ab[0] * cp[0] + ab[1] * cp[1] + ab[2] * cp[2]
        d6 = ac[0] * cp[0] + ac[1] * cp[1] + ac[2] * cp[2]
        vc = d1 * d4 - d3 * d2
        vb = d5 * d2 - d1 * d6
        va = d3 * d6 - d5 * d4
        if d3 >= 0 and d4 <= d3:
            w = (0.0, 1.0, 0.0)
        elif d6 >= 0 and d5 <= d6:
            w = (0.0, 0.0, 1.0)
        elif vc <= 0 and d1 >= 0 and d3 <= 0:
            t = d1 / (d1 - d3)
            w = (1.0 - t, t, 0.0)
        elif vb <= 0 and d2 >= 0 and d6 <= 0:
            t = d2 / (d2 - d6)
            w = (1.0 - t, 0.0, t)
        elif va <= 0 and (d4 - d3) >= 0 and (d5 - d6) >= 0:
            t = (d4 - d3) / ((d4 - d3) + (d5 - d6))
            w = (0.0, 1.0 - t, t)
        else:
            den = 1.0 / (va + vb + vc)
            v, u = vb * den, vc * den
            w = (1.0 - v - u, v, u)
    q = [w[0] * a[i] + w[1] * b[i] + w[2] * c[i] for i in range(3)]
    return (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2, w


class Shell:
    def __init__(self, disp, nodes, elems):
        n = len(disp)
        bad = [i for i, x in nodes.items()
               if i > n or max(abs(x[k] - disp[i - 1][k]) for k in range(3)) > 1e-5]
        if bad:
            sys.exit(f'wing_disp.csv and the .inp are not the same mesh: {len(bad)} nodes of '
                     f'the .inp missing or at other coordinates (e.g. node {bad[0]}).\n'
                     f'Use the rw_shell_*_apdl.inp of the same flap angle and mesh level.')
        self.x = {i: disp[i - 1][:3] for i in nodes}
        self.u = {i: disp[i - 1][3:] for i in nodes}
        self.tri = []
        self.tri_region = []
        self.node_tri = {}
        for region, conn in elems:
            for t in sub_triangles(conn):
                if len(set(t)) < 3:
                    continue
                k = len(self.tri)
                self.tri.append(t)
                self.tri_region.append(region)
                for v in t:
                    self.node_tri.setdefault(v, []).append(k)
        self.regions = sorted(set(self.tri_region))
        self.grid = {}
        for i in self.node_tri:
            x = self.x[i]
            self.grid.setdefault((int(math.floor(x[0] / CELL)), int(math.floor(x[1] / CELL)),
                                  int(math.floor(x[2] / CELL))), []).append(i)
        self.umax = max(math.sqrt(sum(c * c for c in self.u[i])) for i in self.node_tri)

    def nearest_nodes(self, p, far, k=6):
        """Up to k shell nodes nearest to p, searching up to the distance far."""
        c = (int(math.floor(p[0] / CELL)), int(math.floor(p[1] / CELL)),
             int(math.floor(p[2] / CELL)))
        rmax = int(math.ceil(far / CELL)) + 1
        found = []
        r = 1
        while r <= rmax:
            found = []
            for i in range(c[0] - r, c[0] + r + 1):
                for j in range(c[1] - r, c[1] + r + 1):
                    for l in range(c[2] - r, c[2] + r + 1):
                        found.extend(self.grid.get((i, j, l), ()))
            if len(found) >= k:
                break
            r += 1
        if not found:
            return []
        x = self.x
        found.sort(key=lambda n: (x[n][0] - p[0]) ** 2 + (x[n][1] - p[1]) ** 2
                   + (x[n][2] - p[2]) ** 2)
        return found[:k]

    def coarse_grid(self, h):
        """Grid of cell h: {cell: [(region, node)]} (a node of several regions in each)."""
        self.ch = h
        self.cgrid = {}
        for n, ts in self.node_tri.items():
            x = self.x[n]
            key = (int(math.floor(x[0] / h)), int(math.floor(x[1] / h)), int(math.floor(x[2] / h)))
            for r in set(self.tri_region[t] for t in ts):
                self.cgrid.setdefault(key, []).append((r, n))

    def blended(self, p, radius, fixed):
        """Displacement near the shell, smooth between the parts of the wing:
        u = sum_r u_r / d_r^2 / sum_r 1 / d_r^2 over the regions r (mainplane,
        flap, endplates, ... and the fixed walls) within radius, u_r and d_r of
        the closest triangle of region r. On a wall it is the displacement of
        that wall; in the slot between two parts it changes smoothly from one to
        the other. Returns (u, distance to the closest region) or (None, None)."""
        h = self.ch
        c = (int(math.floor(p[0] / h)), int(math.floor(p[1] / h)), int(math.floor(p[2] / h)))
        m = int(math.ceil(radius / h))
        byreg = {}
        for i in range(c[0] - m, c[0] + m + 1):
            for j in range(c[1] - m, c[1] + m + 1):
                for l in range(c[2] - m, c[2] + m + 1):
                    for r, n in self.cgrid.get((i, j, l), ()):
                        byreg.setdefault(r, []).append(n)
        dfix = None
        if fixed:
            for i in range(c[0] - m, c[0] + m + 1):
                for j in range(c[1] - m, c[1] + m + 1):
                    for l in range(c[2] - m, c[2] + m + 1):
                        for x in fixed.get((i, j, l), ()):
                            d2 = (x[0] - p[0]) ** 2 + (x[1] - p[1]) ** 2 + (x[2] - p[2]) ** 2
                            if dfix is None or d2 < dfix:
                                dfix = d2
        if not byreg and dfix is None:
            return None, None
        x = self.x
        parts = []
        for r, ns in byreg.items():
            ns.sort(key=lambda n: (x[n][0] - p[0]) ** 2 + (x[n][1] - p[1]) ** 2 + (x[n][2] - p[2]) ** 2)
            best = None
            seen = set()
            for n in ns[:4]:
                for t in self.node_tri[n]:
                    if t in seen or self.tri_region[t] != r:
                        continue
                    seen.add(t)
                    a, b, cc = self.tri[t]
                    d2, w = closest_on_triangle(p, x[a], x[b], x[cc])
                    if best is None or d2 < best[0]:
                        best = (d2, w, (a, b, cc))
            if best is not None and best[0] < radius * radius:
                d2, w, (a, b, cc) = best
                ua, ub, uc = self.u[a], self.u[b], self.u[cc]
                parts.append((d2, tuple(w[0] * ua[k] + w[1] * ub[k] + w[2] * uc[k] for k in range(3))))
        if dfix is not None and dfix < radius * radius:
            parts.append((dfix, (0.0, 0.0, 0.0)))
        if not parts:
            return None, None
        dmin2 = min(d2 for d2, _ in parts)
        if dmin2 < 1e-18:
            return min(parts)[1], 0.0
        sw = sum(1.0 / d2 for d2, _ in parts)
        u = tuple(sum(v[k] / d2 for d2, v in parts) / sw for k in range(3))
        return u, math.sqrt(dmin2)

    def displacement(self, p, far):
        """(displacement, distance to the shell); None if farther than far."""
        best = None
        seen = set()
        for n in self.nearest_nodes(p, far):
            for t in self.node_tri[n]:
                if t in seen:
                    continue
                seen.add(t)
                a, b, c = self.tri[t]
                d2, w = closest_on_triangle(p, self.x[a], self.x[b], self.x[c])
                if best is None or d2 < best[0]:
                    best = (d2, w, (a, b, c))
        if best is None or best[0] > far * far:
            return None, (math.sqrt(best[0]) if best else None)
        d2, w, (a, b, c) = best
        ua, ub, uc = self.u[a], self.u[b], self.u[c]
        return tuple(w[0] * ua[i] + w[1] * ub[i] + w[2] * uc[i] for i in range(3)), math.sqrt(d2)


# ---------------------------------------------------------------- CFD mesh
def foam_body(path):
    """Text of an ASCII OpenFOAM file after its FoamFile header (comments removed)."""
    with open(path, 'rb') as f:
        raw = f.read()
    try:
        text = raw.decode('ascii')
    except UnicodeDecodeError:
        sys.exit(f'{path} is binary: convert the mesh to ASCII first '
                 f'(writeFormat ascii in system/controlDict, then foamFormatConvert -constant)')
    m = re.search(r'FoamFile\s*\{.*?\}', text, re.S)
    head = m.group(0) if m else ''
    if re.search(r'format\s+binary', head):
        sys.exit(f'{path} is binary: convert the mesh to ASCII first')
    body = text[m.end():] if m else text
    body = re.sub(r'/\*.*?\*/', '', body, flags=re.S)
    return re.sub(r'//[^\n]*', '', body), head


def read_points(path):
    body, _ = foam_body(path)
    i = body.index('(')
    n = int(body[:i].split()[-1])
    nums = body[i + 1:].replace('(', ' ').replace(')', ' ').split()
    if len(nums) < 3 * n:
        sys.exit(f'{path}: {n} points expected, {len(nums) // 3} read')
    v = [float(s) for s in nums[:3 * n]]
    return [(v[3 * k], v[3 * k + 1], v[3 * k + 2]) for k in range(n)]


def read_faces(path, needed):
    """Faces (lists of point labels) for the face labels in the set `needed`."""
    body, head = foam_body(path)
    faces = {}
    if 'faceCompactList' in head:
        parts = re.findall(r'(\d+)\s*\(([^()]*)\)', body)
        off = [int(s) for s in parts[0][1].split()]
        lab = parts[1][1].split()
        for f in needed:
            faces[f] = [int(s) for s in lab[off[f]:off[f + 1]]]
        return faces
    i = body.index('(')
    lo, hi = min(needed), max(needed)
    for k, m in enumerate(re.finditer(r'\d+\s*\(([^()]*)\)', body[i + 1:])):
        if k > hi:
            break
        if k >= lo and k in needed:
            faces[k] = [int(s) for s in m.group(1).split()]
    if len(faces) != len(needed):
        sys.exit(f'{path}: {len(needed)} faces needed, {len(faces)} read')
    return faces


def read_boundary(path):
    body, _ = foam_body(path)
    i = body.index('(')
    patches = []
    for m in re.finditer(r'(\S+)\s*\{([^{}]*)\}', body[i + 1:]):
        d = dict(re.findall(r'(\w+)\s+([^;]+);', m.group(2)))
        patches.append((m.group(1), d['type'], int(d['nFaces']), int(d['startFace'])))
    return patches


def wing(patches):
    return [p for p in patches if p[1] == 'wall' and p[0] != 'ground']


def write_point_displacement(path, patches, values):
    out = [HEADER.format(cls='pointVectorField', loc='0', obj='pointDisplacement'),
           'dimensions      [0 1 0 0 0 0 0];\n\ninternalField   uniform (0 0 0);\n\n'
           'boundaryField\n{\n']
    for name, typ, _, _ in patches:
        out.append(f'    {name}\n    {{\n')
        if name in values:
            v = values[name]
            out.append('        type            fixedValue;\n')
            out.append(f'        value           nonuniform List<vector> {len(v)}\n        (\n')
            out.extend(f'({u[0]:.6e} {u[1]:.6e} {u[2]:.6e})\n' for u in v)
            out.append('        );\n')
        elif typ in CONSTRAINT:
            out.append(f'        type            {typ};\n')
        else:
            out.append('        type            fixedValue;\n        value           uniform (0 0 0);\n')
        out.append('    }\n')
    out.append('}\n\n// ' + '*' * 73 + ' //\n')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(''.join(out))


def write_points(path, pts):
    """Rewrite an ASCII points file with new coordinates (same header)."""
    with open(path) as f:
        text = f.read()
    m = re.search(r'FoamFile\s*\{.*?\}', text, re.S)
    rest = text[m.end():]
    i = rest.index('(')
    head = text[:m.end()] + rest[:i]
    with open(path, 'w') as f:
        f.write(head)
        f.write('(\n')
        f.write(''.join(f'({x:.10g} {y:.10g} {z:.10g})\n' for x, y, z in pts))
        f.write(')\n\n\n// ' + '*' * 73 + ' //\n')


def fixed_points(roots, shell, far, fixed_patches):
    """Grid of the CFD wall points farther than far from the shell (they do not
    move: rearWing_mount), of all the processors, so that the points shared by
    two processors get the same correction."""
    h = shell.ch
    grid = {}
    for root in roots:
        mesh = os.path.join(root, 'constant', 'polyMesh')
        wp = wing(read_boundary(os.path.join(mesh, 'boundary')))
        needed = set()
        for _, _, nf, sf in wp:
            needed.update(range(sf, sf + nf))
        if not needed:
            continue
        faces = read_faces(os.path.join(mesh, 'faces'), needed)
        pts = read_points(os.path.join(mesh, 'points'))
        fixed_pts = set()
        for name, _, nf, sf in wp:
            if name in fixed_patches:
                for fl in range(sf, sf + nf):
                    fixed_pts.update(faces[fl])
        for v in set(v for f in faces.values() for v in f):
            u, _ = (None, None) if v in fixed_pts else shell.displacement(pts[v], far)
            if u is None:
                x = pts[v]
                grid.setdefault((int(math.floor(x[0] / h)), int(math.floor(x[1] / h)),
                                 int(math.floor(x[2] / h))), []).append(x)
    return grid


def wall_keys(roots):
    """Coordinates (rounded to 1e-9 m) of the wing wall points of all the
    processors. A point on a processor boundary can be a wall point on one
    processor only (the wall face is on the other side): it must keep the wall
    displacement on both, or the two copies of the point differ and the
    processor faces no longer match."""
    keys = set()
    for root in roots:
        mesh = os.path.join(root, 'constant', 'polyMesh')
        wp = wing(read_boundary(os.path.join(mesh, 'boundary')))
        needed = set()
        for _, _, nf, sf in wp:
            needed.update(range(sf, sf + nf))
        if not needed:
            continue
        faces = read_faces(os.path.join(mesh, 'faces'), needed)
        pts = read_points(os.path.join(mesh, 'points'))
        for v in set(v for f in faces.values() for v in f):
            keys.add(point_key(pts[v]))
    return keys


def point_key(x):
    return (round(x[0] * 1e9), round(x[1] * 1e9), round(x[2] * 1e9))


def correct(root, shell, far, blend, moved_time='1'):
    """Near-wall correction of the points moved by moveDynamicMesh (see above)."""
    mesh = os.path.join(root, 'constant', 'polyMesh')
    p0 = read_points(os.path.join(mesh, 'points'))
    p1_path = os.path.join(root, moved_time, 'polyMesh', 'points')
    p1 = read_points(p1_path)
    if len(p1) != len(p0):
        sys.exit(f'{p1_path}: {len(p1)} points, {len(p0)} in constant/polyMesh')
    patches = read_boundary(os.path.join(mesh, 'boundary'))
    wp = wing(patches)
    needed = set()
    for _, _, nf, sf in wp:
        needed.update(range(sf, sf + nf))
    faces = read_faces(os.path.join(mesh, 'faces'), needed) if needed else {}
    wall = set(v for f in faces.values() for v in f)
    fixed = FIXED          # wall points that do not move, of all the processors
    out = list(p1)
    n, dumax = 0, 0.0
    for v in range(len(p0)):
        if v in wall:
            continue
        p = p0[v]
        us, d = shell.blended(p, blend, fixed)
        if us is None or d >= blend:
            continue
        if point_key(p) in WALLKEYS:    # wall point of another processor
            continue
        f = 0.5 * (1.0 + math.cos(math.pi * d / blend))
        q = p1[v]
        ul = (q[0] - p[0], q[1] - p[1], q[2] - p[2])
        u = [f * us[k] + (1.0 - f) * ul[k] for k in range(3)]
        out[v] = (p[0] + u[0], p[1] + u[1], p[2] + u[2])
        dumax = max(dumax, math.sqrt(sum((u[k] - ul[k]) ** 2 for k in range(3))))
        n += 1
    write_points(p1_path, out)
    return n, dumax


def write_dynamic_mesh_dict(path, names):
    with open(path, 'w') as f:
        f.write(HEADER.format(cls='dictionary', loc='constant', obj='dynamicMeshDict'))
        f.write('// written by tools/pointDisplacement.py for Allrun.morph (removed at its end):\n'
                '// the mesh is moved once by moveDynamicMesh with the wall displacement of\n'
                '// 0/pointDisplacement. Quadratic inverse-distance diffusivity: the cells near\n'
                '// the wing move almost rigidly with it (the boundary layer keeps its\n'
                '// thickness), the larger cells far away absorb the deformation.\n\n'
                'dynamicFvMesh       dynamicMotionSolverFvMesh;\n\n'
                'motionSolverLibs    ("libfvMotionSolvers.so");\n\n'
                'solver              displacementLaplacian;\n\n'
                'displacementLaplacianCoeffs\n{\n'
                f'    diffusivity     quadratic inverseDistance ({" ".join(names)});\n'
                '}\n\n// ' + '*' * 73 + ' //\n')


# ---------------------------------------------------------------- main
SHELL = None
FIXED = {}
WALLKEYS = set()


def _correct_job(job):
    root, far, blend = job
    return correct(root, SHELL, far, blend)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('-disp', required=True, help='wing_disp.csv of Ansys')
    ap.add_argument('-fem', required=True, help='rw_shell_*_apdl.inp of the same model')
    ap.add_argument('-case', default='.', help='case folder (default: .)')
    ap.add_argument('-far', type=float, default=0.02,
                    help='wall points farther than this from the shell: zero displacement [m]')
    ap.add_argument('-fixed', nargs='*', default=['rearWing_mount'],
                    help='wall patches that do not move (not in the shell model: the support)')
    ap.add_argument('-correct', action='store_true',
                    help='near-wall correction of processor*/1/polyMesh/points (after moveDynamicMesh)')
    ap.add_argument('-blend', type=float, default=0.03,
                    help='-correct: distance from the shell of the blended region [m]; '
                         'also the radius of u_shell on the walls')
    ap.add_argument('-wallProject', action='store_true',
                    help='walls: displacement of the closest shell triangle (the old method) '
                         'instead of u_shell, the field of the near-wall correction')
    a = ap.parse_args()
    t0 = time.time()

    disp = read_disp(a.disp)
    nodes, elems = read_inp(a.fem)
    shell = Shell(disp, nodes, elems)
    print(f'shell: {len(nodes)} nodes, {len(elems)} elements, {len(shell.tri)} triangles; '
          f'max displacement {shell.umax * 1000:.2f} mm')

    procs = sorted(glob.glob(os.path.join(a.case, 'processor[0-9]*')),
                   key=lambda s: int(re.findall(r'\d+$', s)[0]))
    roots = procs if procs else [a.case]

    if a.correct:
        global SHELL, FIXED, WALLKEYS
        shell.coarse_grid(max(a.blend / 3.0, CELL))
        SHELL = shell
        FIXED = fixed_points(roots, shell, a.far, a.fixed)
        WALLKEYS = wall_keys(roots) if len(roots) > 1 else set()
        jobs = [(r, a.far, a.blend) for r in roots]
        try:
            import multiprocessing as mp
            with mp.get_context('fork').Pool(min(len(jobs), os.cpu_count() or 1)) as pool:
                res = pool.map(_correct_job, jobs)
        except (ImportError, OSError):
            res = [_correct_job(j) for j in jobs]
        for r, (n, du) in zip(roots, res):
            print(f'{r}: {n} points within {a.blend * 1000:g} mm of the shell corrected, '
                  f'max change {du * 1000:.2f} mm')
        print(f'near-wall correction done ({time.time() - t0:.0f} s)')
        return
    # wall displacement: u_shell, the same field as the near-wall correction
    # (smooth between the parts of the wing), so that the layer cells and the
    # wall under them move alike; the closest triangle decides only whether a
    # point is within -far of the shell
    if not a.wallProject:
        shell.coarse_grid(max(a.blend / 3.0, CELL))
        fixedgrid = fixed_points(roots, shell, a.far, a.fixed)
    stats = {}
    names = None
    nfar, dmax = 0, 0.0
    for root in roots:
        mesh = os.path.join(root, 'constant', 'polyMesh')
        patches = read_boundary(os.path.join(mesh, 'boundary'))
        wp = wing(patches)
        if names is None:
            names = [p[0] for p in wp]
            if not names:
                sys.exit(f'{mesh}/boundary: no wall patches')
        needed = set()
        for _, _, nf, sf in wp:
            needed.update(range(sf, sf + nf))
        faces = read_faces(os.path.join(mesh, 'faces'), needed) if needed else {}
        points = read_points(os.path.join(mesh, 'points'))
        values = {}
        for name, _, nf, sf in wp:
            order, seen = [], set()
            for fl in range(sf, sf + nf):       # OpenFOAM order of the patch points:
                for v in faces[fl]:             # first appearance in the faces
                    if v not in seen:
                        seen.add(v)
                        order.append(v)
            vals = []
            s = stats.setdefault(name, [0, 0.0, 0, 0.0])
            for v in order:
                u, d = (None, None) if name in a.fixed else shell.displacement(points[v], a.far)
                if u is not None and not a.wallProject:
                    ub, _ = shell.blended(points[v], a.blend, fixedgrid)
                    if ub is not None:
                        u = ub
                if u is None:
                    u = (0.0, 0.0, 0.0)
                    nfar += 1
                    s[2] += 1
                else:
                    dmax = max(dmax, d)
                    s[3] = max(s[3], d)
                vals.append(u)
                s[0] += 1
                s[1] = max(s[1], math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2))
            values[name] = vals
        write_point_displacement(os.path.join(root, '0', 'pointDisplacement'), patches, values)
        print(f'{root}: {sum(len(v) for v in values.values())} wall points')

    write_dynamic_mesh_dict(os.path.join(a.case, 'constant', 'dynamicMeshDict'), names)

    print('\npatch                        points   max |u| [mm]   fixed (u = 0)   max distance to shell [mm]')
    for name in names:
        s = stats.get(name, [0, 0.0, 0, 0.0])
        print(f'{name:26s} {s[0]:9d} {s[1] * 1000:12.2f} {s[2]:12d} {s[3] * 1000:16.2f}')
    umax = max(s[1] for s in stats.values())
    print(f'\nmax displacement: CFD walls {umax * 1000:.2f} mm, shell {shell.umax * 1000:.2f} mm')
    print(f'wall points that do not move (patches {" ".join(a.fixed)}, or farther than {a.far * 1000:g} mm from the shell): {nfar}')
    print(f'max distance of the other wall points from the shell: {dmax * 1000:.2f} mm')
    if umax < 0.9 * shell.umax:
        print('WARNING: the CFD walls move less than the shell: check that the .inp, the CSV '
              'and the mesh are of the same flap angle')
    print(f'written {len(roots)} x 0/pointDisplacement, constant/dynamicMeshDict '
          f'({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
