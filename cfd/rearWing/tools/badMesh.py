#!/usr/bin/env python3
"""Where are the bad cells/faces of the moved mesh (sets written by checkMesh)?
Run in the case folder after a failed Allrun.morph (mesh in ascii, time 1 present):
    python3 badMesh.py
For the cell sets (zeroVolumeCells, highAspectRatioCells) and the face sets
(wrongOrientedFaces, skewFaces): processor, centre before the motion, motion of
its points, and for the faces the patch."""
import glob, re

def body(path):
    txt = open(path).read()
    txt = re.sub(r'/\*.*?\*/', '', txt, flags=re.S)
    txt = re.sub(r'//[^\n]*', '', txt)
    if 'FoamFile' in txt:
        txt = txt[txt.index('}') + 1:]
    m = re.search(r'(\d+)\s*\(', txt)
    return int(m.group(1)), txt[m.end():]

def points(path):
    n, b = body(path)
    return [tuple(map(float, s.split())) for s in re.findall(r'\(([^()]*)\)', b)[:n]]

def faces(path):
    n, b = body(path)
    return [list(map(int, s.split())) for s in re.findall(r'\d+\(([^()]*)\)', b)[:n]]

def labels(path):
    n, b = body(path)
    return list(map(int, re.findall(r'-?\d+', b[:b.index(')')])))[:n]

def patches(path):
    out = []
    for name, bd in re.findall(r'\n\s*(\w+)\s*\{([^{}]*)\}', open(path).read()):
        s = re.search(r'startFace\s+(\d+)', bd); n = re.search(r'nFaces\s+(\d+)', bd)
        if s and n: out.append((name, int(s.group(1)), int(n.group(1))))
    return out

def report(tag, pts, P0, P1, extra=''):
    c = [sum(P0[i][k] for i in pts) / len(pts) for k in range(3)]
    d = max(sum((P1[i][k] - P0[i][k]) ** 2 for k in range(3)) ** 0.5 for i in pts) * 1e3
    print(f'{tag}: centre ({c[0]:.4f} {c[1]:.4f} {c[2]:.4f}) m, max motion of its points {d:.1f} mm {extra}')

for proc in sorted(glob.glob('processor*'), key=lambda p: int(p[9:])):
    sd = f'{proc}/1/polyMesh/sets'
    have = {s: glob.glob(f'{sd}/{s}') for s in ('zeroVolumeCells', 'highAspectRatioCells', 'wrongOrientedFaces', 'skewFaces')}
    if not any(have.values()):
        continue
    m = f'{proc}/constant/polyMesh'
    P0, P1, F = points(f'{m}/points'), points(f'{proc}/1/polyMesh/points'), faces(f'{m}/faces')
    B = patches(f'{m}/boundary')
    cellsets = [s for s in ('zeroVolumeCells', 'highAspectRatioCells') if have[s]]
    if cellsets:
        own, nei = labels(f'{m}/owner'), labels(f'{m}/neighbour')
        want = set()
        for s in cellsets: want.update(labels(have[s][0]))
        cp = {c: set() for c in want}
        for f, o in enumerate(own):
            if o in want: cp[o].update(F[f])
        for f, n in enumerate(nei):
            if n in want: cp[n].update(F[f])
        for s in cellsets:
            for c in labels(have[s][0]):
                report(f'{proc} {s} cell {c}', list(cp[c]), P0, P1)
    for s in ('wrongOrientedFaces', 'skewFaces'):
        if not have[s]: continue
        for f in labels(have[s][0])[:10]:
            where = 'internal'
            for name, st, n in B:
                if st <= f < st + n: where = name
            report(f'{proc} {s} face {f}', F[f], P0, P1, f'({where})')
