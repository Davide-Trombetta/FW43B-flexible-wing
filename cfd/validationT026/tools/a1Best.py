#!/usr/bin/env python3
"""
a1Best.py -- the a1 of k-omega SST with the smallest error against the
experiment (Tyrrell 026 wing, Zerihan 2001) at one incidence.

Usage (on the PC, from the root of the repository, runs extracted in
results/validation/T026/alpha<ALPHA>/a1_<a1>/):
    python3 cfd/validationT026/tools/a1Best.py results/validation/T026/alpha13
            [--exp fixed|free] [--metric sum|sigma|both|cl|cd]
            [-o results/validation/T026/a1_best_alpha13]

Input   <folder>/a1_*/report/results/validation.csv   one per run (scripts/report)
        (runs a1_<a1>_yp<y> of the y+ check are left out)
Experiment (read from the figures of the thesis, columns CL, CD by incidence)
        --exp fixed (default): experiment_fixed.csv, transition fixed with trip
             strips at x/c = 0.1 (chapter 6, Figure 20): turbulent boundary
             layer from near the leading edge, as assumed by k-omega SST
        --exp free: experiment.csv, free transition (chapter 3, Figure 4),
             laminar to x/c ~ 0.3 (the values in validation.csv)
        both are drawn in the plot; the chosen one is the reference
Error   eCL = (CL_CFD - CL_exp) / CL_exp,  eCD = (CD_CFD - CD_exp) / CD_exp  [%]
        --metric sum (default): E = |eCL| + |eCD| [%], the two errors weigh the same
        --metric sigma: the errors divided by their uncertainty,
             zCL = (CL_CFD - CL_exp) / sCL,  zCD = (CD_CFD - CD_exp) / sCD,
             s = sqrt(reading error of Figure 4 of the thesis^2 + standard
             error of the CFD mean^2) (reading error: CL 0.01; CD 0.002 at
             1 deg, 0.005 at 11 deg, 0.01 at 13 deg), E = sqrt((zCL^2 + zCD^2) / 2):
             a difference counts only if it is larger than what the data can
             resolve; E < 1: CFD within the uncertainty of the experiment
        --metric both: E = sqrt((eCL^2 + eCD^2) / 2) [%]: the larger error (CD)
             dominates, small differences of it decide
        --metric cl: E = |eCL|      --metric cd: E = |eCD|
Choice  the run with the smallest E; with three or more values of a1 also a
        parabola through the three runs around the minimum (in log a1), whose
        vertex estimates the best a1 between the tested values.
Output  <name>.csv, <name>.png (CL, CD and errors against a1), summary on screen.
"""
import argparse
import csv
import glob
import math
import os
import sys


READ_CL = 0.01                                     # reading error of CL (Figures 4 and 20 of the thesis)
READ_CD = {1.0: 0.002, 11.0: 0.005, 13.0: 0.01}    # reading error of CD
CASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # cfd/validationT026
EXP_FILE = {'fixed': 'experiment_fixed.csv', 'free': 'experiment.csv'}
EXP_LABEL = {'fixed': 'experiment, transition fixed (Zerihan 2001, Fig. 20)',
             'free': 'experiment, transition free (Zerihan 2001, Fig. 4)'}


def fnum(v, d=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return d


def experiment(kind, alpha):
    """CL, CD of the experiment `kind` at the quoted incidence alpha (None if missing)."""
    f = os.path.join(CASE, EXP_FILE[kind])
    if not os.path.isfile(f):
        return None
    with open(f) as fh:
        for r in csv.DictReader(fh):
            if abs(fnum(r['alpha_quoted_deg'], 1e9) - alpha) < 1e-6:
                return fnum(r['CL']), fnum(r['CD'])
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folder', help='folder of one incidence, e.g. results/validation/T026/alpha13')
    ap.add_argument('--exp', choices=('fixed', 'free'), default='fixed')
    ap.add_argument('--metric', choices=('sum', 'sigma', 'both', 'cl', 'cd'), default='sum')
    ap.add_argument('-o', '--out', default=None)
    a = ap.parse_args()
    folder = a.folder.rstrip('/')
    out = a.out or os.path.join(os.path.dirname(folder) or '.', f'a1_best_{os.path.basename(folder)}')

    runs = []
    for f in sorted(glob.glob(os.path.join(folder, 'a1_*', 'report', 'results', 'validation.csv'))):
        name = f.split(os.sep)[-4]
        if '_yp' in name:
            continue
        with open(f) as fh:
            for r in csv.DictReader(fh):
                x = {'run': name, 'a1': fnum(r['a1']), 'alpha': fnum(r['alpha']), 'status': r.get('status', ''),
                     'mesh': r.get('mesh', ''), 'CL': fnum(r['Cl_downforce']), 'CLse': fnum(r.get('ClStdError'), 0),
                     'CD': fnum(r['Cd']), 'CDse': fnum(r.get('CdStdError'), 0),
                     'CLexp': fnum(r['CL_exp']), 'CDexp': fnum(r['CD_exp'])}
                if None in (x['a1'], x['CL'], x['CD'], x['CLexp'], x['CDexp']):
                    print(f'warning: {f}: incomplete, skipped', file=sys.stderr); continue
                runs.append(x)
    if not runs:
        sys.exit(f'no validation.csv in {folder}/a1_*/report/results/')
    if len({r['alpha'] for r in runs}) > 1:
        sys.exit(f'runs at different incidences in {folder}: give the folder of one incidence')
    runs.sort(key=lambda r: r['a1'])
    alpha = runs[0]['alpha']
    exps = {k: experiment(k, alpha) for k in EXP_FILE}
    if a.exp == 'free' and exps['free'] is None:
        exps['free'] = (runs[0]['CLexp'], runs[0]['CDexp'])      # values written by scripts/report
    if exps[a.exp] is None:
        sys.exit(f'no {EXP_FILE[a.exp]} value at {alpha:g} deg in {CASE}')
    for r in runs:
        r['CLexp'], r['CDexp'] = exps[a.exp]
    for r in runs:
        r['eCL'] = 100 * (r['CL'] - r['CLexp']) / r['CLexp']
        r['eCD'] = 100 * (r['CD'] - r['CDexp']) / r['CDexp']
        sCL = math.hypot(READ_CL, r['CLse'])
        sCD = math.hypot(READ_CD.get(r['alpha'], 0.01), r['CDse'])
        r['zCL'] = (r['CL'] - r['CLexp']) / sCL
        r['zCD'] = (r['CD'] - r['CDexp']) / sCD
        r['E'] = {'sum': abs(r['eCL']) + abs(r['eCD']),
                  'sigma': math.sqrt((r['zCL'] ** 2 + r['zCD'] ** 2) / 2),
                  'both': math.sqrt((r['eCL'] ** 2 + r['eCD'] ** 2) / 2),
                  'cl': abs(r['eCL']), 'cd': abs(r['eCD'])}[a.metric]
    best = min(runs, key=lambda r: r['E'])
    TOL = 0.5                      # 0.5 % (percent metrics) or 0.5 sigma (sigma)
    unit = 'sigma' if a.metric == 'sigma' else '%'

    # parabola through the minimum and its neighbours (x = log a1)
    est = None
    i = runs.index(best)
    flat = False
    if len(runs) >= 3 and 0 < i < len(runs) - 1:
        p = runs[i - 1:i + 2]
        # a minimum shallower than 0.5 % on one side: the error is flat there
        # (e.g. a1 above about 0.5, where the limiter of SST is not active):
        # no parabola, the values are equivalent
        flat = min(p[0]['E'], p[2]['E']) - best['E'] < TOL
    # a steep side (error more than 2 times the minimum): a jump (onset of the
    # separation), not a parabola: no estimate in between
    steep = (len(runs) >= 3 and 0 < i < len(runs) - 1 and not flat
             and max(runs[i - 1]['E'], runs[i + 1]['E']) > 2 * max(best['E'], 1e-9))
    if len(runs) >= 3 and 0 < i < len(runs) - 1 and not flat and not steep:
        x = [math.log(r['a1']) for r in p]; y = [r['E'] for r in p]
        den = (x[0] - x[1]) * (x[0] - x[2]) * (x[1] - x[2])
        A = (x[2] * (y[1] - y[0]) + x[1] * (y[0] - y[2]) + x[0] * (y[2] - y[1])) / den
        B = (x[2] ** 2 * (y[0] - y[1]) + x[1] ** 2 * (y[2] - y[0]) + x[0] ** 2 * (y[1] - y[2])) / den
        if A > 0:
            xv = -B / (2 * A); est = (math.exp(xv), A * xv ** 2 + B * xv + (y[0] - A * x[0] ** 2 - B * x[0]))

    lab = {'sum': '|CL error| + |CD error| [%]',
           'sigma': 'RMS of the CL and CD errors divided by their uncertainty [sigma]',
           'both': 'RMS of the CL and CD errors [%]', 'cl': '|CL error| [%]', 'cd': '|CD error| [%]'}[a.metric]
    print(f"incidence {alpha:g} deg (quoted); {EXP_LABEL[a.exp]}: CL = {runs[0]['CLexp']:g}, "
          f"CD = {runs[0]['CDexp']:g}; error E = {lab}\n")
    print(f"{'a1':>6} {'CL':>8} {'err %':>7} {'z':>6} {'CD':>8} {'err %':>7} {'z':>6} {'E':>6}  status")
    for r in runs:
        print(f"{r['a1']:6.3g} {r['CL']:8.4f} {r['eCL']:+7.1f} {r['zCL']:+6.1f} {r['CD']:8.4f} {r['eCD']:+7.1f} "
              f"{r['zCD']:+6.1f} {r['E']:6.2f}  {r['status']}{'   <- best' if r is best else ''}")
    print(f"\nbest a1 = {best['a1']:g}: CL {best['eCL']:+.1f} %, CD {best['eCD']:+.1f} % (E = {best['E']:.2f} {unit})")
    close = [r for r in runs if r is not best and r['E'] - best['E'] < TOL]
    if close:
        print(f'within {TOL} {unit} of it: a1 = ' + ', '.join(f"{r['a1']:g}" for r in close)
              + ' (the data cannot tell them apart)')
    if est:
        print(f'parabola through the minimum: best a1 about {est[0]:.2f} (E about {est[1]:.2f} {unit}), '
              'to be checked with a run at that value')
    elif steep:
        j = i - 1 if runs[i - 1]['E'] > runs[i + 1]['E'] else i + 1
        print(f"the error jumps between a1 = {runs[j]['a1']:g} and {best['a1']:g} (onset of the separation): "
              f"a run in between (e.g. {0.5 * (runs[j]['a1'] + best['a1']):.3g}) shows where; "
              'the result is very sensitive to a1 there')
    elif flat:
        print('the error is flat around the minimum: those a1 give the same result, no better value in between')
    elif len(runs) >= 3:
        print('the minimum is at the end of the tested range: try a1 beyond it')
    if not best['status'].startswith('converged'):
        print(f"warning: the best run is not converged (status {best['status']})")

    with open(out + '.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['a1', 'CL', 'CL_exp', 'CL_error_pct', 'CD', 'CD_exp', 'CD_error_pct', 'E_pct', 'status', 'best'])
        for r in runs:
            w.writerow([f"{r['a1']:g}", f"{r['CL']:.5f}", r['CLexp'], f"{r['eCL']:.2f}", f"{r['CD']:.5f}", r['CDexp'],
                        f"{r['eCD']:.2f}", f"{r['E']:.2f}", r['status'], int(r is best)])

    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except ImportError:
        print('matplotlib not found: no plot'); return
    x = [r['a1'] for r in runs]
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.0))
    other = 'free' if a.exp == 'fixed' else 'fixed'
    for k, (q, se, e, band, lab2) in enumerate((('CL', 'CLse', 'CLexp', READ_CL, '$C_L$ (downforce)'),
                                                ('CD', 'CDse', 'CDexp', READ_CD.get(alpha, 0.01), '$C_D$'))):
        ax[k].errorbar(x, [r[q] for r in runs], yerr=[r[se] for r in runs], marker='o', capsize=3, label='CFD')
        ev = runs[0][e]
        ax[k].axhline(ev, color='k', ls='--', label=EXP_LABEL[a.exp].replace('experiment, ', 'exp., '))
        ax[k].axhspan(ev - band, ev + band, color='0.85', zorder=0, label='reading error')
        if exps[other]:
            ax[k].axhline(exps[other][k], color='0.5', ls=':',
                          label=EXP_LABEL[other].replace('experiment, ', 'exp., ') + ' (not used)')
        ax[k].plot(best['a1'], best[q], 'o', ms=9, color='C3', mec='k', zorder=5, label=f"best: a1 = {best['a1']:g}")
        ax[k].set_ylabel(lab2)
    # total error E only (its parts are in the csv and on the screen)
    if a.metric == 'sigma':
        ax[2].axhspan(0, 1, color='0.85', zorder=0, label='within 1 σ')
        ax[2].set_ylabel('total error E [σ]')
    else:
        ax[2].set_ylabel('total error E [%]')
    ax[2].plot(x, [r['E'] for r in runs], 'o-', color='C0', label=f'E ({a.metric})')
    ax[2].plot(best['a1'], best['E'], 'o', ms=9, color='C3', mec='k', zorder=5, label=f"best: a1 = {best['a1']:g}")
    ax[2].set_ylim(bottom=0)
    for k in range(3):
        ax[k].set_xscale('log'); ax[k].set_xticks(x)
        ax[k].set_xticklabels([f'{v:g}' for v in x], rotation=45, fontsize=8)
        ax[k].axvline(best['a1'], color='C3', lw=1, alpha=0.4, zorder=0)
        ax[k].minorticks_off(); ax[k].set_xlabel('$a_1$'); ax[k].grid(alpha=0.3)
    # one legend for the CL and CD panels, below them (same entries), so it hides no data
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=len(l), fontsize=8, frameon=False)
    ax[2].legend(fontsize=8)
    fig.suptitle(f"Tyrrell 026 wing, quoted incidence {alpha:g} deg: k-ω SST $a_1$ against the experiment "
                 f"(transition {a.exp})")
    fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig(out + '.png', dpi=150)
    print(f'\nwritten {out}.csv, {out}.png')


if __name__ == '__main__':
    main()
