#!/usr/bin/env python3
"""
flapAngle.py -- STL of the FW43B rear wing with another flap angle, made in
the same way as FW43B_rearWing_flap_<-4..+4>deg.stl.

Usage (from geometry/):
    python3 flapAngle.py -8 -10 -12          writes FW43B_rearWing_flap_-8deg.stl, ...

How the existing angles were made (README.md), and how this script does it:
  - rearWing_flap: rigid rotation about the spanwise axis through its leading
    edge (x = 4.0235 m, z = 0.9270 m); positive = steeper flap;
  - rearWing_drsPod (central part of the flap, DRS link): each vertex is
    blended between its original position and the rotated one,
        P = P0 + w (R(theta) P0 - P0),   w in [0, 1] fixed for each vertex,
    so that it follows the flap smoothly;
  - all the other regions do not move.
The weights w are taken from the -4 deg STL (least squares, vertex by vertex):
with them this model reproduces the -4, -2, +2, +4 deg STLs within 1e-7 m. The
triangles are the same, in the same order; the normals of the moved ones are
recomputed.
For angles beyond +-4 deg the blend is extrapolated. With the weights of the
-4 deg STL, which change abruptly between neighbouring vertices near the link
of the flap, the pod surface folds over itself at large angles (at -12 deg 33
triangles turned upside down, 76 mm2, near x = 4.08 m, y = 0, z = 0.99 m), and
simpleFoam diverged there (omega). So the weights between 0 and 1 are
replaced by a smooth (harmonic) interpolation on the pod surface:
  - vertices that do not move (w = 0) and vertices that move with the flap
    (w >= 0.999) keep their weight;
  - the others solve the discrete Laplace equation sum_j (w_j - w_i) = 0 over
    the edges of the pod triangles (vertices merged by position).
Result (pod triangles turned more than 90 deg): -4 deg original STL 6 (3.5 mm2),
-12 deg 5 (8.5 mm2) instead of 33 (76 mm2). The pod differs from the
original one by at most 3.7 mm at -4 deg (0.2 mm on average); the flap and the
other regions are unchanged. Use this script only for the angles that do not
exist in the repository (-4..+4 deg are the original STLs).
"""
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

XH, ZH = 4.0235, 0.9270                     # hinge: leading edge of the flap [m]
BASE = 'FW43B_rearWing_flap_0deg.stl'
REF = 'FW43B_rearWing_flap_-4deg.stl'       # gives the weights of the blend
REF_ANGLE = -4.0


def read(path):
    lines = open(path).read().splitlines()
    V, reg, cur = [], [], None
    for l in lines:
        s = l.split()
        if s and s[0] == 'solid':
            cur = s[1]
        elif s and s[0] == 'vertex':
            V.append([float(x) for x in s[1:4]]); reg.append(cur)
    return lines, np.array(V), np.array(reg)


def rotate(P, ang):
    a = np.radians(ang)
    X, Z = P[:, 0] - XH, P[:, 2] - ZH
    Q = P.copy()
    Q[:, 0] = XH + X * np.cos(a) - Z * np.sin(a)
    Q[:, 2] = ZH + X * np.sin(a) + Z * np.cos(a)
    return Q


def harmonic(V0, w, sel):
    """Smooth weights on the selected triangles (pod): w = 0 and w >= 0.999 kept,
    the others harmonic (uniform graph Laplacian, vertices merged by position)."""
    idx = np.where(sel)[0]
    key = np.round(V0[idx] * 1e7).astype(np.int64)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    n = inv.max() + 1
    wu = np.zeros(n)
    np.maximum.at(wu, inv, w[idx])
    t = inv.reshape(-1, 3)
    i = np.concatenate([t[:, 0], t[:, 1], t[:, 2], t[:, 1], t[:, 2], t[:, 0]])
    j = np.concatenate([t[:, 1], t[:, 2], t[:, 0], t[:, 0], t[:, 1], t[:, 2]])
    A = sp.coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n)).tocsr()
    A.data[:] = 1.0
    L = sp.diags(np.asarray(A.sum(1)).ravel()) - A
    fix = (wu <= 1e-6) | (wu >= 0.999)
    free = ~fix
    wu[free] = sla.spsolve(L[free][:, free].tocsc(), -L[free][:, fix] @ wu[fix])
    out = w.copy()
    out[idx] = np.clip(wu[inv], 0.0, 1.0)
    return out


def folded(V0, V, sel):
    """Pod triangles turned by more than 90 deg with respect to 0 deg: number, area [mm2]."""
    def n(P):
        T = P.reshape(-1, 3, 3)
        c = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        return c, np.linalg.norm(c, axis=1)
    c0, a0 = n(V0)
    c1, a1 = n(V)
    s = sel.reshape(-1, 3)[:, 0]
    f = s & ((c0 * c1).sum(1) < 0)
    return int(f.sum()), 0.5e6 * a1[f].sum()


def main():
    angles = [float(a) for a in sys.argv[1:]]
    if not angles:
        sys.exit(__doc__)
    lines, V0, R = read(BASE)
    _, Vr, Rr = read(REF)
    if len(Vr) != len(V0) or (Rr != R).any():
        sys.exit(f'{REF} and {BASE} do not have the same triangles')
    flap, pod = R == 'rearWing_flap', R == 'rearWing_drsPod'
    D = rotate(V0, REF_ANGLE) - V0
    den = (D * D).sum(1)
    w = np.zeros(len(V0))
    w[flap] = 1.0
    m = pod & (den > 0)
    w[m] = ((Vr - V0) * D).sum(1)[m] / den[m]
    w = np.clip(w, 0.0, 1.0)
    w_ref = w.copy()
    w = harmonic(V0, w, pod)

    # check: the model reproduces the existing angles
    for a in (-4, -2, 2, 4):
        f = f'FW43B_rearWing_flap_{a:+d}deg.stl'
        if os.path.exists(f):
            V = V0 + w[:, None] * (rotate(V0, a) - V0)
            err = np.abs(V - read(f)[1]).max()
            print(f'check {f}: max difference {err * 1e3:.2f} mm (pod only, smoothed weights)')

    for ang in angles:
        V = V0 + w[:, None] * (rotate(V0, ang) - V0)
        nf, af = folded(V0, V, pod)
        nr, ar = folded(V0, V0 + w_ref[:, None] * (rotate(V0, ang) - V0), pod)
        print(f'{ang:+g} deg: folded pod triangles {nf} ({af:.1f} mm2); '
              f'with the weights of the -4 deg STL {nr} ({ar:.1f} mm2)')
        T = V.reshape(-1, 3, 3)
        moved = (w.reshape(-1, 3) > 0).any(1)
        out, k, t = [], 0, 0
        for l in lines:
            s = l.split()
            if s and s[0] == 'facet':
                if moved[t]:
                    n = np.cross(T[t, 1] - T[t, 0], T[t, 2] - T[t, 0])
                    n /= max(np.linalg.norm(n), 1e-30)
                    l = f'  facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}'
                t += 1
            elif s and s[0] == 'vertex':
                if w[k] > 0:
                    l = f'      vertex {V[k, 0]:.7f} {V[k, 1]:.7f} {V[k, 2]:.7f}'
                k += 1
            out.append(l)
        name = f'FW43B_rearWing_flap_{ang:+g}deg.stl'.replace('+0deg', '0deg')
        open(name, 'w').write('\n'.join(out) + '\n')
        # flap chord angle to the horizontal (README: 66.3 deg at 0)
        print(f'written {name}: flap rotated {ang:+g} deg about x = {XH}, z = {ZH} '
              f'(flap chord about {66.3 + ang:.1f} deg to the horizontal)')


if __name__ == '__main__':
    main()
