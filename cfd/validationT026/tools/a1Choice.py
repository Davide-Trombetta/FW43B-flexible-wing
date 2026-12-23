#!/usr/bin/env python3
"""
a1Choice.py -- choice of the k-omega SST a1 from the validation runs of the
Tyrrell 026 wing (Zerihan 2001), for use in the FW43B study.

Usage (on the PC, from the root of the repository, after extracting the runs):
    python3 cfd/validationT026/tools/a1Choice.py results/validation/T026
            [-o results/validation/T026/a1_choice] [--yplus]

Input
    <folder>/alpha<A>/a1_<a1>/report/results/validation.csv   one per run
        (written by 'scripts/report results'; runs a1_<a1>_yp<y> only with --yplus)
    cfd/validationT026/experiment.csv                           experiment
        (or --experiment <file>)

What it compares
 1. Absolute values: CL (downforce) and CD of each run against the experiment
    at the same quoted incidence.
 2. Increments from the attached incidence 1 deg: dCL = CL(alpha) - CL(1),
    dCD = CD(alpha) - CD(1), CFD against experiment. Errors common to every
    incidence (wind-tunnel walls of the experiment, free transition against a
    fully turbulent CFD, endplate position, ...) cancel to first order in the
    increments, while a1 only acts where the flow separates (11, 13 deg): the
    increments are the quantity on which a1 is chosen.
    The 1 deg value used for a run is the 1 deg run with the same a1 if there
    is one, otherwise the mean of the 1 deg runs (the script prints how much
    they differ: at 1 deg a1 should not matter).
 3. The drop after the maximum, CL(13) - CL(11), when both incidences are there.

Choice
    For each a1, the error of every increment is divided by its uncertainty
        sigma = sqrt(reading error of the experiment at both incidences
                     + standard errors of the CFD means at both incidences)
    (reading errors of Figure 4 of the thesis: CL 0.01; CD 0.002 at 1 deg,
    0.005 at 11 deg, 0.01 at 13 deg), and the score of the a1 is the RMS of
    these normalised errors of dCL over the separated incidences (CL is what the
    study needs: downforce; dCD is reported and can be added with --wcd).
    The best a1 has the smallest score; if the next one is within one unit
    (one sigma), the two cannot be told apart with these data.

Output (-o <name>)
    <name>.csv   every run with values, errors and increments
    <name>.md    tables and the choice, to paste in the report
    <name>.png   CL and CD against incidence for each a1, with the experiment,
                 and the normalised increment errors (needs matplotlib)
"""
import argparse
import csv
import glob
import math
import os
import re
import sys

ATTACHED = 1.0                                     # quoted incidence of the reference run
READ_CL = 0.01                                     # reading error of CL (Figure 4 of the thesis)
READ_CD = {1.0: 0.002, 11.0: 0.005, 13.0: 0.01}    # reading error of CD


def fnum(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def read_runs(folder, yplus):
    runs = []
    pat = os.path.join(folder, 'alpha*', 'a1_*', 'report', 'results', 'validation.csv')
    for f in sorted(glob.glob(pat)):
        name = f.split(os.sep)[-4]
        if '_yp' in name and not yplus:
            continue
        with open(f) as fh:
            for r in csv.DictReader(fh):
                run = {'run': os.path.join(f.split(os.sep)[-5], name),
                       'alpha': fnum(r['alpha']), 'a1': fnum(r['a1']), 'mesh': r.get('mesh', ''),
                       'status': r.get('status', ''), 'iterations': r.get('iterations', ''),
                       'CL': fnum(r['Cl_downforce']), 'CLse': fnum(r.get('ClStdError'), 0.0),
                       'CD': fnum(r['Cd']), 'CDse': fnum(r.get('CdStdError'), 0.0),
                       'yplus': re.search(r'_yp([0-9.]+)', name).group(1) if '_yp' in name else ''}
                if None in (run['alpha'], run['a1'], run['CL'], run['CD']):
                    print(f'warning: {f}: incomplete line, skipped', file=sys.stderr)
                    continue
                runs.append(run)
    return runs


def read_experiment(path):
    exp = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            exp[float(r['alpha_quoted_deg'])] = (float(r['CL']), float(r['CD']))
    return exp


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folder', help='folder with alpha<A>/a1_<a1>/ (e.g. results/validation/T026)')
    ap.add_argument('-o', '--out', default=None, help='output name (default <folder>/a1_choice)')
    ap.add_argument('--experiment', default=os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                         '..', 'experiment.csv'))
    ap.add_argument('--yplus', action='store_true', help='include the y+ sensitivity runs')
    ap.add_argument('--wcd', type=float, default=0.0,
                    help='weight of the dCD errors in the score (default 0: CL only)')
    a = ap.parse_args()
    out = a.out or os.path.join(a.folder, 'a1_choice')

    exp = read_experiment(a.experiment)
    runs = read_runs(a.folder, a.yplus)
    if not runs:
        sys.exit(f'no validation.csv under {a.folder}/alpha*/a1_*/report/results/')
    runs.sort(key=lambda r: (r['alpha'], r['a1'], r['yplus']))

    # ---------------------------------------------------------------- checks
    notes = []
    for r in runs:
        if not r['status'].startswith('converged'):
            notes.append(f"{r['run']}: status '{r['status']}' (not converged): value less reliable")
        if r['CLse'] > 0.005:
            notes.append(f"{r['run']}: standard error of CL {r['CLse']:.4f} (> 0.005): the steady solution "
                         f"oscillates (separated flow?)")
    meshes = sorted({r['mesh'] for r in runs})
    if len(meshes) > 1:
        notes.append(f"runs with different meshes {meshes}: compare a1 on the same mesh")

    # ------------------------------------------------- absolute comparison
    for r in runs:
        e = exp.get(r['alpha'])
        r['CLexp'], r['CDexp'] = e if e else (None, None)
        r['eCL'] = 100 * (r['CL'] - e[0]) / e[0] if e else None
        r['eCD'] = 100 * (r['CD'] - e[1]) / e[1] if e else None

    # ------------------------------------------------------- 1 deg reference
    ref = [r for r in runs if r['alpha'] == ATTACHED and not r['yplus']]
    if not ref:
        sys.exit(f'no run at {ATTACHED:g} deg: the increments need the attached reference '
                 f'(qsub -v A1=0.31,ALPHA=1 OpenFOAMJob_validation.sh)')
    refMean = (sum(r['CL'] for r in ref) / len(ref), sum(r['CD'] for r in ref) / len(ref),
               max(r['CLse'] for r in ref), max(r['CDse'] for r in ref))
    spreadCL = max(r['CL'] for r in ref) - min(r['CL'] for r in ref)
    spreadCD = max(r['CD'] for r in ref) - min(r['CD'] for r in ref)
    if len(ref) > 1:
        refA1 = ', '.join(format(r['a1'], 'g') for r in ref)
        notes.append(f"at {ATTACHED:g} deg the runs with a1 = {refA1} differ by "
                     f"{spreadCL:.4f} in CL and {spreadCD:.4f} in CD"
                     + (" (a1 does not matter with attached flow, as expected)" if spreadCL < 0.01 else
                        " (larger than expected: check those runs)"))
    refBy = {r['a1']: (r['CL'], r['CD'], r['CLse'], r['CDse']) for r in ref}

    def reference(a1):
        return refBy.get(a1, refMean)

    CLexp1, CDexp1 = exp[ATTACHED]
    for r in runs:
        r['dCL'] = r['dCD'] = r['dCLexp'] = r['dCDexp'] = r['zCL'] = r['zCD'] = None
        if r['alpha'] == ATTACHED or r['alpha'] not in exp:
            continue
        c1, d1, s1, t1 = reference(r['a1'])
        r['dCL'], r['dCD'] = r['CL'] - c1, r['CD'] - d1
        r['dCLexp'], r['dCDexp'] = r['CLexp'] - CLexp1, r['CDexp'] - CDexp1
        sCL = math.sqrt(2 * READ_CL ** 2 + r['CLse'] ** 2 + s1 ** 2)
        sCD = math.sqrt(READ_CD.get(r['alpha'], 0.01) ** 2 + READ_CD[ATTACHED] ** 2 + r['CDse'] ** 2 + t1 ** 2)
        r['zCL'] = (r['dCL'] - r['dCLexp']) / sCL
        r['zCD'] = (r['dCD'] - r['dCDexp']) / sCD

    # ----------------------------------------- drop after the maximum (13 - 11)
    drop = {}
    if 11.0 in exp and 13.0 in exp:
        e = exp[13.0][0] - exp[11.0][0]
        for a1 in sorted({r['a1'] for r in runs}):
            r11 = [r for r in runs if r['alpha'] == 11.0 and r['a1'] == a1 and not r['yplus']]
            r13 = [r for r in runs if r['alpha'] == 13.0 and r['a1'] == a1 and not r['yplus']]
            if r11 and r13:
                drop[a1] = (r13[0]['CL'] - r11[0]['CL'], e)

    # ------------------------------------------------------------------ score
    scores = {}
    for a1 in sorted({r['a1'] for r in runs if r['zCL'] is not None and not r['yplus']}):
        z = [r for r in runs if r['a1'] == a1 and r['zCL'] is not None and not r['yplus']]
        s = sum(r['zCL'] ** 2 + a.wcd * r['zCD'] ** 2 for r in z) / len(z)
        scores[a1] = (math.sqrt(s / (1 + a.wcd)), sorted(r['alpha'] for r in z))
    allAngles = sorted({ang for _, angs in scores.values() for ang in angs})
    complete = {k: v for k, v in scores.items() if v[1] == allAngles}
    ranking = sorted(complete.items(), key=lambda kv: kv[1][0])
    for k in sorted(set(scores) - set(complete)):
        notes.append(f"a1 = {k:g}: runs only at {scores[k][1]} deg (all a1: {allAngles}), left out of the ranking")

    # ----------------------------------------------------------------- output
    keys = ['run', 'alpha', 'a1', 'mesh', 'yplus', 'status', 'iterations', 'CL', 'CLse', 'CLexp', 'eCL',
            'CD', 'CDse', 'CDexp', 'eCD', 'dCL', 'dCLexp', 'zCL', 'dCD', 'dCDexp', 'zCD']
    with open(out + '.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction='ignore'); w.writeheader()
        for r in runs:
            w.writerow({k: ('' if r.get(k) is None else (f'{r[k]:.5g}' if isinstance(r[k], float) else r[k]))
                        for k in keys})

    def f(v, fmt):
        return '–' if v is None else format(v, fmt)
    L = ['# Choice of a1 (k-ω SST) on the Tyrrell 026 wing', '',
         f'Experiment: Zerihan (2001), `{os.path.basename(a.experiment)}`; runs in `{a.folder}`; '
         f'meshes: {", ".join(meshes)}.', '',
         '## Absolute values', '',
         '| α [°] | a1 | C_L CFD | C_L exp | error | C_D CFD | C_D exp | error | status |',
         '|---|---|---|---|---|---|---|---|---|']
    for r in runs:
        L.append(f"| {r['alpha']:g} | {r['a1']:g}{' (y+ ' + r['yplus'] + ')' if r['yplus'] else ''} | "
                 f"{r['CL']:.4f} | {f(r['CLexp'], '.3f')} | {f(r['eCL'], '+.1f')} % | {r['CD']:.4f} | "
                 f"{f(r['CDexp'], '.3f')} | {f(r['eCD'], '+.1f')} % | {r['status']} |")
    L += ['', f'## Increments from {ATTACHED:g}° (errors common to all incidences cancel)', '',
          '| α [°] | a1 | ΔC_L CFD | ΔC_L exp | error / σ | ΔC_D CFD | ΔC_D exp | error / σ |',
          '|---|---|---|---|---|---|---|---|']
    for r in runs:
        if r['zCL'] is not None and not r['yplus']:
            L.append(f"| {r['alpha']:g} | {r['a1']:g} | {r['dCL']:+.4f} | {r['dCLexp']:+.3f} | {r['zCL']:+.2f} | "
                     f"{r['dCD']:+.4f} | {r['dCDexp']:+.3f} | {r['zCD']:+.2f} |")
    if drop:
        L += ['', '## Drop after the maximum, C_L(13°) − C_L(11°)', '', '| a1 | CFD | experiment |', '|---|---|---|']
        for a1, (c, e) in sorted(drop.items()):
            L.append(f'| {a1:g} | {c:+.4f} | {e:+.3f} |')
    L += ['', '## Ranking', '',
          f"Score: RMS over α = {', '.join(f'{x:g}' for x in allAngles)}° of (ΔC_L error / σ)"
          + (f' and {a.wcd:g} × (ΔC_D error / σ)' if a.wcd else '') + '; σ = reading error of the experiment '
          'and standard error of the CFD means. Below 1: within the uncertainty.', '',
          '| rank | a1 | score |', '|---|---|---|']
    for i, (a1, (s, _)) in enumerate(ranking, 1):
        L.append(f'| {i} | {a1:g} | {s:.2f} |')
    if ranking:
        best = ranking[0]
        L += ['', f'**Best a1 = {best[0]:g}** (score {best[1][0]:.2f}).']
        if len(ranking) > 1 and ranking[1][1][0] - best[1][0] < 1:
            close = [f'{k:g}' for k, (s, _) in ranking[1:] if s - best[1][0] < 1]
            L.append(f'Within one σ of it: a1 = {", ".join(close)}: with these data they cannot be told apart; '
                     'prefer the standard value 0.31 if it is among them, otherwise add a more separated incidence.')
        if best[1][0] > 2:
            L.append('The best score is above 2: no a1 reproduces the increments within the uncertainty; '
                     'the difference is not (only) due to a1.')
    if notes:
        L += ['', '## Notes', ''] + [f'- {n}' for n in notes]
    with open(out + '.md', 'w') as fh:
        fh.write('\n'.join(L) + '\n')
    print('\n'.join(L))

    # ------------------------------------------------------------------ plots
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        print('\nmatplotlib not found: no plot'); return
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    ea = sorted(exp)
    ax[0].errorbar(ea, [exp[x][0] for x in ea], yerr=READ_CL, fmt='ks', capsize=3, label='experiment')
    ax[1].errorbar(ea, [exp[x][1] for x in ea], yerr=[READ_CD.get(x, 0.01) for x in ea], fmt='ks', capsize=3,
                   label='experiment')
    for a1 in sorted({r['a1'] for r in runs if not r['yplus']}):
        rr = [r for r in runs if r['a1'] == a1 and not r['yplus']]
        x = [r['alpha'] for r in rr]
        ax[0].errorbar(x, [r['CL'] for r in rr], yerr=[r['CLse'] for r in rr], marker='o', capsize=2, label=f'a1 = {a1:g}')
        ax[1].errorbar(x, [r['CD'] for r in rr], yerr=[r['CDse'] for r in rr], marker='o', capsize=2, label=f'a1 = {a1:g}')
    for k, lab in ((0, '$C_L$ (downforce)'), (1, '$C_D$')):
        ax[k].set_xlabel('quoted incidence [°]'); ax[k].set_ylabel(lab); ax[k].grid(alpha=0.3); ax[k].legend(fontsize=8)
    a1s = sorted(scores)
    for j, ang in enumerate(allAngles):
        zz = []
        for a1 in a1s:
            m = [r['zCL'] for r in runs if r['a1'] == a1 and r['alpha'] == ang and r['zCL'] is not None and not r['yplus']]
            zz.append(m[0] if m else float('nan'))
        w = 0.8 / max(len(allAngles), 1)
        ax[2].bar([i + (j - (len(allAngles) - 1) / 2) * w for i in range(len(a1s))], zz, width=w, label=f'{ang:g}°')
    ax[2].axhspan(-1, 1, color='0.85', zorder=0, label='within 1 σ')
    ax[2].axhline(0, color='k', lw=0.8)
    ax[2].set_xticks(range(len(a1s))); ax[2].set_xticklabels([f'{x:g}' for x in a1s])
    ax[2].set_xlabel('$a_1$'); ax[2].set_ylabel(f'(ΔC_L CFD − exp) / σ, from {ATTACHED:g}°')
    ax[2].grid(alpha=0.3, axis='y'); ax[2].legend(fontsize=8)
    fig.suptitle('Tyrrell 026 wing (Zerihan 2001): choice of a1 of k-ω SST')
    fig.tight_layout(); fig.savefig(out + '.png', dpi=150)
    print(f'\nwritten {out}.csv, {out}.md, {out}.png')


if __name__ == '__main__':
    main()
