#!/usr/bin/env python3
"""
wing_deformation.py -- how the FEM deformation changes the wing sections:
rigid motion of mainplane and flap, change of the profile shape (camber),
rotation of the flap relative to the mainplane and change of the slot gap,
section by section along the span.

Usage (from the root of the repository):
    python3 fsi/wing_deformation.py structure/flap_0deg/ansys/rw_shell_medium_apdl.inp \
            structure/flap_0deg/ansys/wing_disp.csv [-o results/U86/flap0/deformation] \
            [--stations 21] [--scale 1]

Input
    shell mesh   rw_shell_<level>_apdl.inp (N, EN and '! --- region NAME' lines,
                 written by ansys/tools/to_apdl.py): regions MAINPLANE and FLAP
    wing_disp.csv  run_wing_apdl.inp, load step 2: one line per node number
                 (line i = node i): X, Y, Z, UX, UY, UZ in metres, undeformed
                 coordinates (frame of the CFD: x along the flow, y span, z up)

Method, for each station y_k along the span and each element (mainplane, flap)
    nodes of the element within a band |y - y_k| < b (b from the mesh size);
    their undeformed (x, z) P and deformed (x + ux, z + uz) P' positions are
    fitted with a 2D rigid motion P' = R(theta) P + t (least squares,
    Procrustes/Kabsch). That gives
      heave dz     vertical displacement of the quarter chord [mm]
      dx           streamwise displacement of the quarter chord [mm]
      dalpha       rotation of the section [deg]; > 0: trailing edge up,
                   i.e. more incidence of the inverted wing (more downforce);
                   < 0: the element flattens
      shape        what is left after the rigid motion: change of the shape of
                   the profile (camber, thickness), RMS and maximum over the
                   nodes [mm], also as a fraction of the chord [%]
    flap relative rotation = dalpha(flap) - dalpha(mainplane): < 0 the flap
        flattens relative to the mainplane (the 'mini-DRS' effect: less overall
        camber of the wing, less downforce and drag)
    slot gap = minimum distance between mainplane and flap in the section,
        undeformed and deformed; > 0 change: the slot opens

Output (-o <name>)
    <name>.csv   one line per station
    <name>.txt   summary (centre, extremes, means)
    <name>.png   the quantities along the span, and the centre section
                 undeformed and deformed (displacements x --scale)
"""
import argparse
import math
import re
import sys

import numpy as np


def read_apdl(path):
    nodes = {}; reg = 'ALL'; regnodes = {}
    for line in open(path):
        if line.startswith('N,'):
            a = line.split(','); nodes[int(a[1])] = [float(v) for v in a[2:5]]
        elif line.startswith('EN,'):
            a = [int(v) for v in line.split(',')[1:10]]
            regnodes.setdefault(reg, set()).update(a[1:])
        else:
            m = re.match(r'!\s*---\s*region\s+(\w+)', line, re.I)
            if m:
                reg = m.group(1).upper()
    return nodes, {k: np.array(sorted(v)) for k, v in regnodes.items()}


def read_disp(path):
    D = np.loadtxt(path, delimiter=',', ndmin=2)
    if D.shape[1] != 6:
        sys.exit(f'{path}: expected 6 columns X, Y, Z, UX, UY, UZ')
    return D            # row i-1 = node i


def rigid2d(P, Q):
    """least-squares rotation + translation Q ~ R P + t (2D Kabsch)"""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1; R = Vt.T @ U.T
    t = qc - R @ pc
    return R, t, math.atan2(R[1, 0], R[0, 0])


def section(X, U, idx, y0, b):
    m = np.abs(X[idx, 1] - y0) < b
    s = idx[m]
    return X[s][:, [0, 2]], (X[s] + U[s])[:, [0, 2]]


def chord(P):
    le, te = P[P[:, 0].argmin()], P[P[:, 0].argmax()]
    return le, te, np.hypot(*(te - le))


def min_dist(A, B):
    d = np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1))
    return d.min()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('mesh'); ap.add_argument('disp')
    ap.add_argument('-o', '--out', default='wing_deformation')
    ap.add_argument('--stations', type=int, default=21)
    ap.add_argument('--main', default='MAINPLANE'); ap.add_argument('--flap', default='FLAP')
    ap.add_argument('--minGap', type=float, default=2.0,
                    help='stations where mainplane and flap are closer than this [mm] are junctions '
                         '(DRS pod, endplates): written in the csv, left out of the summary (default 2)')
    ap.add_argument('--scale', type=float, default=0.0,
                    help='amplification of the displacements in the section plot (default: automatic)')
    a = ap.parse_args()

    nodes, regs = read_apdl(a.mesh)
    for r in (a.main, a.flap):
        if r not in regs:
            sys.exit(f'region {r} not in {a.mesh} (regions: {", ".join(regs)})')
    D = read_disp(a.disp)
    nmax = max(nodes)
    if len(D) < nmax:
        sys.exit(f'{a.disp}: {len(D)} lines, the mesh has nodes up to {nmax}')
    X = np.zeros((len(D) + 1, 3)); U = np.zeros_like(X)
    X[1:] = D[:, :3]; U[1:] = D[:, 3:]
    # check: coordinates of wing_disp.csv = mesh
    ids = np.array(sorted(nodes))
    err = np.abs(X[ids] - np.array([nodes[i] for i in ids])).max()
    if err > 1e-5:
        sys.exit(f'node coordinates of {a.disp} differ from the mesh by {err:.2e} m: other mesh?')

    im, iff = regs[a.main], regs[a.flap]
    # mesh size: median distance to the nearest node of the flap (small sample)
    s = X[iff[:: max(1, len(iff) // 400)]]
    d = np.sqrt(((s[:, None] - s[None]) ** 2).sum(-1)); d[d == 0] = np.inf
    h = float(np.median(d.min(1)))
    b = 0.75 * h
    y0, y1 = max(X[im, 1].min(), X[iff, 1].min()), min(X[im, 1].max(), X[iff, 1].max())
    ys = np.linspace(y0 + 2 * h, y1 - 2 * h, a.stations)

    rows = []
    for y in ys:
        row = {'y_m': y}
        secs = {}
        for name, idx in (('main', im), ('flap', iff)):
            P, Q = section(X, U, idx, y, b)
            if len(P) < 6:
                row[name + '_n'] = len(P); continue
            R, t, th = rigid2d(P, Q)
            le, te, c = chord(P)
            qc = le + 0.25 * (te - le)
            dqc = R @ qc + t - qc
            res = np.linalg.norm(Q - (P @ R.T + t), axis=1)
            row.update({name + '_n': len(P), name + '_chord_mm': 1e3 * c,
                        name + '_dx_mm': 1e3 * dqc[0], name + '_dz_mm': 1e3 * dqc[1],
                        name + '_dalpha_deg': math.degrees(th),
                        name + '_shape_rms_mm': 1e3 * math.sqrt((res ** 2).mean()),
                        name + '_shape_max_mm': 1e3 * res.max(),
                        name + '_shape_max_pct_c': 100 * res.max() / c})
            secs[name] = (P, Q)
        if 'main' in secs and 'flap' in secs:
            row['flap_rel_deg'] = row['flap_dalpha_deg'] - row['main_dalpha_deg']
            g0 = min_dist(secs['main'][0], secs['flap'][0]); g1 = min_dist(secs['main'][1], secs['flap'][1])
            row.update({'gap0_mm': 1e3 * g0, 'gap1_mm': 1e3 * g1, 'dgap_mm': 1e3 * (g1 - g0)})
            # junctions (DRS pod and link at the centre, endplates at the tips):
            # mainplane and flap meet, the section is not a two-element profile
            row['junction'] = int(g0 < a.minGap * 1e-3)
        rows.append(row)

    keys = ['y_m'] + [f'{e}_{q}' for e in ('main', 'flap') for q in
                      ('n', 'chord_mm', 'dx_mm', 'dz_mm', 'dalpha_deg', 'shape_rms_mm', 'shape_max_mm',
                       'shape_max_pct_c')] + ['flap_rel_deg', 'gap0_mm', 'gap1_mm', 'dgap_mm', 'junction']
    with open(a.out + '.csv', 'w') as fh:
        fh.write(','.join(keys) + '\n')
        for r in rows:
            fh.write(','.join('' if r.get(k) is None else f'{r[k]:.6g}' for k in keys) + '\n')

    ok = [r for r in rows if 'flap_rel_deg' in r and not r['junction']]
    junc = [r['y_m'] for r in rows if r.get('junction')]
    if not ok:
        sys.exit('no station with both elements: check the regions and --stations')
    centre = min(ok, key=lambda r: abs(r['y_m']))

    def stat(k):
        v = np.array([r[k] for r in ok])
        return v.mean(), v.min(), v.max()
    lines = [f'Deformation of the wing sections: {a.disp}', f'mesh {a.mesh}; {len(ok)} stations, '
             f'y = {ok[0]["y_m"]:.3f} ... {ok[-1]["y_m"]:.3f} m, band +-{1e3 * b:.1f} mm',
             'junctions left out (mainplane and flap joined: DRS pod, endplates): y = '
             + (', '.join(f'{v:.3f}' for v in junc) if junc else 'none') + ' m',
             '"centre": the station nearest to y = 0 that is not a junction', '',
             f'{"quantity":42s} {"centre":>9s} {"mean":>9s} {"min":>9s} {"max":>9s}']
    for k, lab in (('main_dz_mm', 'mainplane heave dz [mm] (+ up)'),
                   ('main_dalpha_deg', 'mainplane rotation [deg] (+ TE up)'),
                   ('main_shape_max_mm', 'mainplane shape change, max [mm]'),
                   ('main_shape_max_pct_c', 'mainplane shape change, max [% chord]'),
                   ('flap_dz_mm', 'flap heave dz [mm] (+ up)'),
                   ('flap_dalpha_deg', 'flap rotation [deg] (+ TE up)'),
                   ('flap_shape_max_mm', 'flap shape change, max [mm]'),
                   ('flap_shape_max_pct_c', 'flap shape change, max [% chord]'),
                   ('flap_rel_deg', 'flap rotation relative to mainplane [deg]'),
                   ('gap0_mm', 'slot gap, undeformed [mm]'),
                   ('dgap_mm', 'slot gap change [mm] (+ opens)')):
        m, lo, hi = stat(k)
        lines.append(f'{lab:42s} {centre[k]:9.3f} {m:9.3f} {lo:9.3f} {hi:9.3f}')
    m = stat('flap_rel_deg')[0]
    lines += ['', 'flap relative to mainplane: ' + ('flattens (mini-DRS: less camber of the wing)' if m < 0
                                                    else 'steepens (more camber of the wing)')
              + f', {abs(m):.2f} deg on average; slot ' + ('opens' if stat('dgap_mm')[0] > 0 else 'closes')
              + f' by {abs(stat("dgap_mm")[0]):.2f} mm on average.',
              'shape change of the profiles (after the rigid motion): '
              f'max {max(stat("main_shape_max_pct_c")[2], stat("flap_shape_max_pct_c")[2]):.2f} % of the chord.']
    open(a.out + '.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        print('matplotlib not found: no plot'); return
    y = np.array([r['y_m'] for r in ok])
    fig, ax = plt.subplots(2, 2, figsize=(12, 7.5))
    ax[0, 0].plot(y, [r['main_dz_mm'] for r in ok], 'o-', label='mainplane')
    ax[0, 0].plot(y, [r['flap_dz_mm'] for r in ok], 's-', label='flap')
    ax[0, 0].set_ylabel('heave of the quarter chord dz [mm]')
    ax[0, 1].plot(y, [r['main_dalpha_deg'] for r in ok], 'o-', label='mainplane')
    ax[0, 1].plot(y, [r['flap_dalpha_deg'] for r in ok], 's-', label='flap')
    ax[0, 1].plot(y, [r['flap_rel_deg'] for r in ok], 'k--', label='flap - mainplane')
    ax[0, 1].set_ylabel('rotation [deg] (+ trailing edge up)')
    ax[1, 0].plot(y, [r['dgap_mm'] for r in ok], 'o-', color='C2', label='slot gap change (+ opens)')
    ax[1, 0].plot(y, [r['main_shape_max_mm'] for r in ok], 'o:', color='C0', label='mainplane shape change, max')
    ax[1, 0].plot(y, [r['flap_shape_max_mm'] for r in ok], 's:', color='C1', label='flap shape change, max')
    ax[1, 0].set_ylabel('[mm]')
    for k in ((0, 0), (0, 1), (1, 0)):
        ax[k].set_xlabel('y [m]'); ax[k].grid(alpha=0.3); ax[k].legend(fontsize=8)
    # centre section
    yc = centre['y_m']
    Pm, Qm = section(X, U, im, yc, b); Pf, Qf = section(X, U, iff, yc, b)
    umax = max(np.abs(Qm - Pm).max(), np.abs(Qf - Pf).max(), 1e-9)
    sc = a.scale or round(0.05 * centre['main_chord_mm'] * 1e-3 / umax)
    sc = max(sc, 1)
    for P, Q, c, lab in ((Pm, Qm, 'C0', 'mainplane'), (Pf, Qf, 'C1', 'flap')):
        ax[1, 1].plot(P[:, 0], P[:, 1], '.', color='0.6', ms=3)
        ax[1, 1].plot(P[:, 0] + sc * (Q - P)[:, 0], P[:, 1] + sc * (Q - P)[:, 1], '.', color=c, ms=3, label=lab)
    ax[1, 1].set_aspect('equal'); ax[1, 1].grid(alpha=0.3); ax[1, 1].legend(fontsize=8)
    ax[1, 1].set_title(f'section y = {yc:.3f} m: grey undeformed, colour deformed (x {sc:g})', fontsize=9)
    ax[1, 1].set_xlabel('x [m]'); ax[1, 1].set_ylabel('z [m]')
    fig.suptitle(f'Wing deformation by section: {a.disp}', fontsize=10)
    fig.tight_layout(); fig.savefig(a.out + '.png', dpi=150)
    print(f'written {a.out}.csv, {a.out}.txt, {a.out}.png')


if __name__ == '__main__':
    main()
