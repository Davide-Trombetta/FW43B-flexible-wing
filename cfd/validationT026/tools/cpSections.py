#!/usr/bin/env python3
"""
cpSections.py -- [validation] chordwise Cp and separation of the Tyrrell 026
wing against the pressures of the experiment (Zerihan 2001, Figure 6b).

The local check of the validation: the force coefficients alone do not show
where the flow separates. On two chordwise sections, at the centre and near
the tip, it compares the CFD Cp with the experiment and finds where the
boundary layer of the suction side separates (wall shear stress against the
flow) and how long the separated region is.

Usage (on the PC, needs numpy and matplotlib; one or more runs, unpacked):
    python3 cfd/validationT026/tools/cpSections.py results/validation/T026/alpha13/a1_0.35
            [more runs ...] [--eta 0.182 0.909] [--exp experiment_cp13.csv]
            [-o results/validation/T026/cp_alpha13]

Input   <run>/postProcessing/wingSurfaces/<last time>/walls.vtk  (function
        wingSurfaces: face values of Cp and wallShearStress on the walls)
        experiment_cp13.csv (in cfd/validationT026): Figure 6b read from the
        thesis, quoted incidence 13 deg, transition free; stations "centre"
        and "tip"
Stations eta = y / (b/2) from the symmetry plane: 0.182 and 0.909, the
        quarter-chord positions of the two groups of tappings of the
        suction side (Table 5 of the thesis). The groups are skewed by 22.5 deg
        to the flow; here the sections are at constant y.
Method  the walls cut by the plane y = const (segment of every face that
        crosses it, face values); chord from the leading point (farthest from
        the trailing point) to the trailing point (largest x); x/c along the
        chord; the two sides split at mid-thickness at each x/c; suction side
        = the side with the lower mean Cp.
        Separation: tangential wall shear tau_t = tau . t (t = chord
        direction). Its sign over 0.02 < x/c < 0.15 of the suction side is
        taken as attached flow; the separation point is the first x/c after
        which at least 90 % of the points have the opposite sign up to the
        trailing edge (x/c < 0.98).
        Experiment: the separation point is not measured; the start of the
        constant-pressure plateau of the centre section (x/c about 0.25) is
        the indication of separation given by Zerihan.
Output  <out>.csv   run, station, side, xc, Cp, tau_t
        <out>.txt   separation point and separated length per run and station
        <out>.png   -Cp against x/c, centre and tip, CFD and experiment
"""
import argparse
import csv
import glob
import os
import sys

import numpy as np

CASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # cfd/validationT026
EXP_SEP_CENTRE = 0.25      # start of the plateau of the centre section, Figure 6b


def last_walls(run):
    """Path of walls.vtk at the last write time of the run."""
    d = os.path.join(run, 'postProcessing', 'wingSurfaces')
    times = [t for t in os.listdir(d) if os.path.isfile(os.path.join(d, t, 'walls.vtk'))] \
        if os.path.isdir(d) else []
    if not times:
        sys.exit(f'{run}: no postProcessing/wingSurfaces/<time>/walls.vtk')
    t = max(times, key=float)
    return os.path.join(d, t, 'walls.vtk'), t


def read_vtk(path):
    """Legacy ASCII VTK POLYDATA (OpenFOAM surface writer): points, polygons,
    cell fields (FIELD block or SCALARS/VECTORS)."""
    tok = open(path).read().split()
    i, pts, polys, cell, fields = 0, None, [], False, {}
    while i < len(tok):
        t = tok[i].upper()
        if t == 'POINTS':
            n = int(tok[i + 1])
            pts = np.array(tok[i + 3:i + 3 + 3 * n], float).reshape(n, 3)
            i += 3 + 3 * n
        elif t == 'POLYGONS':
            size = int(tok[i + 2])
            arr = list(map(int, tok[i + 3:i + 3 + size]))
            j = 0
            while j < len(arr):
                k = arr[j]
                polys.append(arr[j + 1:j + 1 + k])
                j += 1 + k
            i += 3 + size
        elif t in ('CELL_DATA', 'POINT_DATA'):
            cell = t == 'CELL_DATA'
            i += 2
        elif t == 'FIELD':
            nf, j = int(tok[i + 2]), i + 3
            for _ in range(nf):
                name, nc, nt = tok[j], int(tok[j + 1]), int(tok[j + 2])
                j += 4
                data = np.array(tok[j:j + nc * nt], float).reshape(nt, nc)
                j += nc * nt
                if cell:
                    fields[name] = data
            i = j
        elif t in ('SCALARS', 'VECTORS'):
            name, nc = tok[i + 1], (1 if t == 'SCALARS' else 3)
            j = i + 3
            if t == 'SCALARS' and tok[j].isdigit():
                j += 1
            if tok[j].upper() == 'LOOKUP_TABLE':
                j += 2
            n = len(polys)
            data = np.array(tok[j:j + nc * n], float).reshape(n, nc)
            if cell:
                fields[name] = data
            i = j + nc * n
        else:
            i += 1
    if pts is None or not polys:
        sys.exit(f'{path}: POINTS/POLYGONS not found')
    for f in ('Cp', 'wallShearStress'):
        if f not in fields:
            sys.exit(f'{path}: no cell field {f} (fields of system/wingSurfaces)')
    return pts, polys, fields


def section(pts, polys, fields, y):
    """Faces crossed by the plane y: midpoint of the cut segment, face values."""
    P, cp, tau = [], [], []
    for k, poly in enumerate(polys):
        v = pts[poly]
        d = v[:, 1] - y
        if d.min() > 0 or d.max() < 0:
            continue
        cuts = []
        for a in range(len(poly)):
            b = (a + 1) % len(poly)
            if (d[a] <= 0 < d[b]) or (d[b] <= 0 < d[a]):
                s = d[a] / (d[a] - d[b])
                cuts.append(v[a] + s * (v[b] - v[a]))
        if len(cuts) >= 2:
            P.append(0.5 * (cuts[0] + cuts[1]))
            cp.append(fields['Cp'][k, 0])
            tau.append(fields['wallShearStress'][k])
    if len(P) < 20:
        return None
    return np.array(P), np.array(cp), np.array(tau)


def chordwise(P, cp, tau):
    """x/c, side and tangential shear of the section points."""
    te = P[np.argmax(P[:, 0])]
    le = P[np.argmax(np.linalg.norm(P - te, axis=1))]
    t = te - le
    c = np.linalg.norm(t)
    t /= c
    n = np.array([-t[2], 0.0, t[0]])                       # normal to the chord in the x-z plane
    xc = (P - le) @ t / c
    # sides: above or below the middle of the section at the same x/c (not the
    # chord line, which the concave side of a cambered profile crosses)
    h = (P - le) @ n
    up = np.zeros(len(xc), bool)
    for i in range(len(xc)):
        m = np.abs(xc - xc[i]) < 0.02
        up[i] = h[i] > 0.5 * (h[m].max() + h[m].min())
    suction = up if cp[up].mean() < cp[~up].mean() else ~up
    return xc, suction, tau @ t, c


def separation(xc, taut, suction):
    """Separation point on the suction side (None if attached)."""
    s = suction & (xc < 0.98)
    x, tt = xc[s], taut[s]
    o = np.argsort(x)
    x, tt = x[o], tt[o]
    ref = tt[(x > 0.02) & (x < 0.15)]
    if len(ref) == 0:
        return None
    rev = np.sign(tt) != np.sign(np.median(ref))
    for i in range(len(x)):
        if x[i] > 0.05 and rev[i] and rev[i:].mean() >= 0.9:
            return x[i]
    return None


def experiment(path):
    if not os.path.isfile(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(l for l in f if not l.startswith('#')))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('runs', nargs='+', help='run folders (results/validation/T026/alpha13/a1_<a1>)')
    ap.add_argument('--eta', nargs=2, type=float, default=(0.182, 0.909),
                    help='stations centre and tip, y/(b/2) from the symmetry plane')
    ap.add_argument('--halfSpan', type=float, default=0.55, help='b/2 [m]')
    ap.add_argument('--yc', type=float, default=None,
                    help='y of the symmetry plane (default: the end of the wing nearest to y = 0)')
    ap.add_argument('--exp', default=os.path.join(CASE, 'experiment_cp13.csv'))
    ap.add_argument('-o', '--out', default=None)
    a = ap.parse_args()
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(a.runs[0].rstrip('/'))), 'cp_sections')

    names = ('centre', 'tip')
    rows, lines, res = [], [], {}
    for run in a.runs:
        label = os.path.basename(run.rstrip('/'))
        path, t = last_walls(run)
        pts, polys, fields = read_vtk(path)
        y0, y1 = pts[:, 1].min(), pts[:, 1].max()
        if a.yc is not None:
            yc = a.yc
        elif y0 < 0 < y1 and abs(y0 + y1) < 0.1 * (y1 - y0):
            yc = 0.5 * (y0 + y1)                      # full span: centre of the wing
        else:
            yc = y0 if abs(y0) < abs(y1) else y1     # half model: symmetry plane
        side = 1.0 if abs(y1 - yc) > abs(y0 - yc) else -1.0          # towards the tip
        lines.append(f'{label} (time {t}, symmetry plane y = {yc:g} m)')
        res[label] = {}
        for name, eta in zip(names, a.eta):
            y = yc + side * eta * a.halfSpan
            s = section(pts, polys, fields, y)
            if s is None:
                lines.append(f'  {name:6s} y = {y:.3f} m: section not found')
                continue
            xc, suction, taut, c = chordwise(*s)
            xs = separation(xc, taut, suction)
            res[label][name] = (xc, s[1], suction, xs)
            for k in range(len(xc)):
                rows.append((label, name, 'suction' if suction[k] else 'pressure',
                             f'{xc[k]:.4f}', f'{s[1][k]:.4f}', f'{taut[k]:.4g}'))
            sep = (f'separation at x/c = {xs:.2f}, separated length {1 - xs:.2f} c'
                   if xs is not None else 'attached up to the trailing edge')
            lines.append(f'  {name:6s} y = {y:.3f} m (eta {eta:g}, chord {c * 1000:.1f} mm): {sep}')

    exp = experiment(a.exp)
    lines.append('')
    lines.append(f'experiment (Figure 6b, transition free): centre, constant-pressure plateau from '
                 f'x/c about {EXP_SEP_CENTRE:g} (separated length about {1 - EXP_SEP_CENTRE:.2f} c); '
                 f'tip, pressure recovery up to the trailing edge (attached)')

    with open(out + '.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(('run', 'station', 'side', 'xc', 'Cp', 'tau_t'))
        w.writerows(rows)
    open(out + '.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True)
    colours = plt.rcParams['axes.prop_cycle'].by_key()['color']
    for k, name in enumerate(names):
        for j, (label, st) in enumerate(res.items()):
            if name not in st:
                continue
            xc, cp, suction, xs = st[name]
            col = colours[j % len(colours)]
            for sd in (True, False):
                m = suction == sd
                o = np.argsort(xc[m])
                ax[k].plot(xc[m][o], -cp[m][o], '-', color=col, lw=1.5,
                           label=f'CFD {label}' if sd else None)
            if xs is not None:
                ax[k].axvline(xs, color=col, ls=':', lw=1.2)
        for sd, mk in (('suction', 'o'), ('pressure', 's')):
            e = [r for r in exp if r['station'] == name and r['side'] == sd]
            if e:
                ax[k].plot([float(r['xc']) for r in e], [-float(r['Cp']) for r in e], mk,
                           mfc='none', color='k', ms=5,
                           label=f'experiment, {sd} side')
        if name == 'centre' and exp:
            ax[k].axvline(EXP_SEP_CENTRE, color='k', ls=':', lw=1.2)
        ax[k].set_title(f'{name}, eta = {a.eta[k]:g}' + ('  (dotted: separation)' if k == 0 else ''))
        ax[k].set_xlabel('x / c')
        ax[k].set_xlim(-0.02, 1.02)
        ax[k].grid(alpha=0.3)
        ax[k].legend(fontsize=8)
    ax[0].set_ylabel('$-C_p$')
    fig.suptitle('Tyrrell 026 wing, quoted incidence 13 deg: chordwise $C_p$, CFD against the experiment '
                 '(Zerihan 2001, Fig. 6b, transition free)')
    fig.tight_layout()
    fig.savefig(out + '.png', dpi=150)
    print(f'\nwritten {out}.csv, {out}.txt, {out}.png')


if __name__ == '__main__':
    main()
