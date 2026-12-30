#!/usr/bin/env python3
"""Mirror-symmetric displacements of the Ansys shell model (plane y = 0).

    python3 fsi/symmetrize_disp.py structure/flap_-8deg/ansys/U86/wing_disp.csv \
            structure/flap_-8deg/ansys/U86/rw_shell_medium_apdl.inp \
            -o structure/flap_-8deg/ansys/U86/wing_disp_sym.csv

The geometry of the wing is nominally symmetric, but the Ansys model is not: the
foot of the right endplate (CAD) is 14 mm shorter than the left one (15 supported
nodes against 36), the shell mesh is not a mirror image and the CFD loads have a
small asymmetry. The displacement of every node becomes the mean of its own and of
the mirror image of the displacement at the mirrored point:

    u_sym(x, y, z) = 1/2 [ u(x, y, z) + S u(x, -y, z) ],   S = diag(1, -1, 1)

u(x, -y, z) from the shell (tools/pointDisplacement.py of cfd/rearWing: closest
sub-triangle, linear interpolation), as for the CFD walls. Output: the same nodes,
coordinates and format as wing_disp.csv (X Y Z UX UY UZ), for Allrun.morph -disp.
Pure Python 3, as pointDisplacement.py.
"""
import argparse, math, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'cfd', 'rearWing', 'tools'))
import pointDisplacement as PD      # noqa: E402


def asym(disp, shell, step=1):
    """|u(p) - S u(Sp)| over the nodes whose mirrored point is on the shell (< 1 mm)"""
    r = []
    for k in range(0, len(disp), step):
        x, y, z, ux, uy, uz = disp[k]
        u, d = shell.displacement((x, -y, z), 0.01)
        if u is None or d > 1e-3:
            continue
        r.append(math.sqrt((ux - u[0]) ** 2 + (uy + u[1]) ** 2 + (uz - u[2]) ** 2))
    r.sort()
    if not r:
        return 0.0, 0.0, 0.0
    return sum(r) / len(r), r[int(0.95 * (len(r) - 1))], r[-1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('disp', help='wing_disp.csv of Ansys (X Y Z UX UY UZ)')
    ap.add_argument('fem', help='shell mesh of the same run (rw_shell_medium_apdl.inp)')
    ap.add_argument('-o', '--out', required=True, help='output csv')
    ap.add_argument('-far', type=float, default=0.02,
                    help='mirrored points farther than this from the shell keep their own u [m]')
    a = ap.parse_args()

    disp = PD.read_disp(a.disp)
    nodes, elems = PD.read_inp(a.fem)
    shell = PD.Shell(disp, nodes, elems)
    before = asym(disp, shell, step=10)

    out, nfar, dmax = [], 0, 0.0
    for x, y, z, ux, uy, uz in disp:
        u, d = shell.displacement((x, -y, z), a.far)
        if u is None:                        # no shell near the mirrored point
            nfar += 1
            out.append((x, y, z, ux, uy, uz))
            continue
        dmax = max(dmax, d)
        out.append((x, y, z, 0.5 * (ux + u[0]), 0.5 * (uy - u[1]), 0.5 * (uz + u[2])))

    with open(a.out, 'w') as fh:
        for r in out:
            fh.write('%16.8E,%16.8E,%16.8E,%16.8E,%16.8E,%16.8E\n' % r)

    after = asym(out, PD.Shell(out, nodes, elems), step=10)
    umax = max(math.sqrt(r[3] ** 2 + r[4] ** 2 + r[5] ** 2) for r in disp)
    umaxs = max(math.sqrt(r[3] ** 2 + r[4] ** 2 + r[5] ** 2) for r in out)
    print('%s: %d nodes; max |u| %.2f mm -> %.2f mm' % (a.disp, len(disp), umax * 1e3, umaxs * 1e3))
    print('mirrored point to shell: max %.2f mm; nodes kept as they are (farther than %.0f mm): %d'
          % (dmax * 1e3, a.far * 1e3, nfar))
    print('asymmetry |u(p) - S u(Sp)| (every 10th node): mean / p95 / max')
    print('   before %.2f / %.2f / %.2f mm' % tuple(v * 1e3 for v in before))
    print('   after  %.2f / %.2f / %.2f mm' % tuple(v * 1e3 for v in after))
    print('written', a.out)


if __name__ == '__main__':
    main()
