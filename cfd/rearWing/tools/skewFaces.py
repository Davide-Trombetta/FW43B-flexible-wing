#!/usr/bin/env python3
"""Where are the skewed faces of the moved mesh (checkMesh set skewFaces)?
Run in the case folder after a failed Allrun.morph (mesh in ascii, time 1 present):
    python3 skewFaces.py
Prints, for every face of the set: processor, face, patch (or internal), centre
before the motion, displacement of its points."""
import glob, os, re

def foam_list(path):
    """entries of an ascii OpenFOAM list file (points, faces, labels)"""
    txt = open(path).read()
    txt = re.sub(r'/\*.*?\*/', '', txt, flags=re.S)
    txt = re.sub(r'//[^\n]*', '', txt)
    txt = txt[txt.index('}') + 1:] if 'FoamFile' in txt else txt
    m = re.search(r'(\d+)\s*\(', txt)
    n, body = int(m.group(1)), txt[m.end():]
    return n, body

def points(path):
    n, b = foam_list(path)
    v = re.findall(r'\(([^()]*)\)', b)[:n]
    return [tuple(map(float, s.split())) for s in v]

def faces(path):
    n, b = foam_list(path)
    v = re.findall(r'\d+\(([^()]*)\)', b)[:n]
    return [list(map(int, s.split())) for s in v]

def labels(path):
    n, b = foam_list(path)
    return list(map(int, re.findall(r'-?\d+', b[:b.index(')')])))[:n]

def patches(path):
    txt = open(path).read()
    out = []
    for name, body in re.findall(r'\n\s*(\w+)\s*\{([^{}]*)\}', txt):
        s = re.search(r'startFace\s+(\d+)', body); n = re.search(r'nFaces\s+(\d+)', body)
        if s and n: out.append((name, int(s.group(1)), int(n.group(1))))
    return out

found = False
for proc in sorted(glob.glob('processor*'), key=lambda p: int(p[9:])):
    sets = glob.glob(f'{proc}/1/polyMesh/sets/skewFaces') + glob.glob(f'{proc}/constant/polyMesh/sets/skewFaces')
    if not sets: continue
    ids = labels(sets[0])
    if not ids: continue
    found = True
    P0 = points(f'{proc}/constant/polyMesh/points'); P1 = points(f'{proc}/1/polyMesh/points')
    F = faces(f'{proc}/constant/polyMesh/faces'); B = patches(f'{proc}/constant/polyMesh/boundary')
    for f in ids:
        where = 'internal'
        for name, s, n in B:
            if s <= f < s + n: where = name
        c = [sum(P0[i][k] for i in F[f]) / len(F[f]) for k in range(3)]
        d = [max(abs(P1[i][k] - P0[i][k]) for i in F[f]) * 1e3 for k in range(3)]
        print(f'{proc} face {f} ({where}): centre ({c[0]:.4f} {c[1]:.4f} {c[2]:.4f}) m, '
              f'max |dx|,|dy|,|dz| of its points ({d[0]:.1f} {d[1]:.1f} {d[2]:.1f}) mm')
if not found:
    print('no skewFaces set found (processor*/1/polyMesh/sets/skewFaces)')
