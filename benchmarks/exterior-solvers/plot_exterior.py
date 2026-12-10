#!/usr/bin/env python3
"""Pareto fronts of the exterior benchmark: error against wall time.

plot_exterior.py META.json OUT_PREFIX LADDER.txt [...]

Errors are divided by B_ref of the filament set (meta.json). Writes
OUT_PREFIX.png (fronts, one panel per surface and filament set),
OUT_PREFIX-fronts.txt (all front points) and OUT_PREFIX-budget.md (smallest
error per method within wall-time budgets, with condition number and peak
memory of that run, and the off-surface errors where the method gives them).
"""
import json
import math
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Okabe-Ito colours, with markers and line styles so that grey prints separate the methods
COL = {'sources': '#0072B2', 'nystrom': '#D55E00', 'biest': '#009E73', 'nestor': '#E69F00',
       'nestor-fade': '#CC79A7'}
STY = {'sources': ('o', '-'), 'nystrom': ('s', '-'), 'biest': ('^', '-'), 'nestor': ('v', '-'),
       'nestor-fade': ('x', '--')}
LAB = {'sources': 'point sources (MILCA)', 'nystrom': 'Nyström (MILCA/FortFEM)', 'biest': 'BIEST',
       'nestor': 'NESTOR (VMEC++)', 'nestor-fade': 'NESTOR + fade (VMEC++ branch)'}
CASES = ('ell', 'qa', 'hsx')
SETS = ('loops-far', 'loops-near', 'helix')
BUDGETS = (0.1, 1.0, 10.0, 100.0)


def value(w, key):
    if key not in w:
        return math.nan
    try:
        return float(w[w.index(key) + 1])
    except ValueError:
        return math.nan


def main():
    meta = json.load(open(sys.argv[1]))
    out = sys.argv[2]
    runs = []
    for path in sys.argv[3:]:
        for line in open(path):
            w = line.split()
            if len(w) < 4 or 'err_max' not in w:
                continue
            c, s, method = w[0], w[1], w[2]
            if method == 'nestor' and 'fade' in path:
                method = 'nestor-fade'
            bref = meta[c][s]['bref']
            runs.append(dict(case=c, set=s, method=method, err=value(w, 'err_max')/bref,
                             rms=value(w, 'err_rms')/bref, off05=value(w, 'off05')/bref,
                             off25=value(w, 'off25')/bref, cond=value(w, 'cond'),
                             time=value(w, 'time'), rss=value(w, 'rss'),
                             threads=value(w, 'threads'),
                             params=' '.join(w[3:w.index('err_max')])))
    plt.rcParams.update({'font.size': 11})
    fig, axs = plt.subplots(len(SETS), len(CASES), figsize=(7.5, 8.6), sharex=True, sharey='row')
    fronts, table = [], []
    for i, s in enumerate(SETS):
        for j, c in enumerate(CASES):
            ax = axs[i, j]
            for m in COL:
                r = sorted((q for q in runs if q['case'] == c and q['set'] == s and q['method'] == m
                            and q['err'] > 0 and q['time'] > 0), key=lambda q: q['time'])
                if not r:
                    continue
                ax.loglog([q['time'] for q in r], [q['err'] for q in r], '.', color=COL[m],
                          alpha=0.15, ms=2)
                front, best = [], math.inf
                for q in r:
                    if q['err'] < best:
                        front.append(q)
                        best = q['err']
                ax.loglog([q['time'] for q in front], [q['err'] for q in front], color=COL[m],
                          marker=STY[m][0], ls=STY[m][1], ms=4, lw=1.2, label=LAB[m])
                fronts += [f"{c} {s} {m} {q['time']:.4f} {q['err']:.3e} {q['params']}" for q in front]
                row = [c, s, LAB[m]]
                for b in BUDGETS:
                    ok = [q for q in front if q['time'] <= b]
                    if ok:
                        q = ok[-1]
                        extra = f", off {q['off05']:.1e}/{q['off25']:.1e}" if not math.isnan(q['off05']) else ''
                        cond = f"cond {q['cond']:.0e}, " if not math.isnan(q['cond']) else ''
                        row.append(f"{q['err']:.1e} ({cond}{q['rss']:.0f} MB{extra})")
                    else:
                        row.append('-')
                table.append(row)
            d = meta[c][s]['dmin_over_a']
            if i == 0:
                ax.set_title(c)
            ax.text(0.04, 0.05, f'$d_f$ = {d:.2f} a', transform=ax.transAxes)
            ax.spines[['top', 'right']].set_visible(False)
            # per-row error range: the 15 decades of the helix row would squeeze the loop fronts
            lo = min(q['err'] for q in runs if q['set'] == s and q['err'] > 0)
            lo = math.floor(math.log10(lo)) - 1
            step = 2 if lo >= -10 else 4
            ax.set_ylim(10.0**lo, 10)
            ax.set_yticks([10.0**k for k in range(0, lo, -step)])
            ax.set_xlim(3e-3, 3e2)
            ax.set_xticks([1e-2, 1, 1e2])
            ax.minorticks_off()
            if i == len(SETS) - 1:
                ax.set_xlabel('setup + solve [s]')
            if j == 0:
                ax.set_ylabel(f'{s}\n' + r'max $|B_t|$ / $B_{\rm ref}$')
    handles = {h.get_label(): h for ax in axs.flat for h in ax.get_lines() if not h.get_label().startswith('_')}
    fig.legend(handles.values(), handles.keys(), frameon=False, loc='lower center', ncol=2)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(out + '.png', dpi=200)
    open(out + '-fronts.txt', 'w').write('\n'.join(fronts) + '\n')
    with open(out + '-budget.md', 'w') as f:
        f.write('Smallest e = max |B_t| / B_ref within each wall-time budget. In brackets: 1-norm '
                'condition estimate (Nyström: 1/2 - D, point sources: R factor of the collocation '
                'matrix), peak resident memory, and off = e_h at h = 0.05 a / 0.25 a.\n\n')
        f.write('| surface | set | method | ' + ' | '.join(f'<= {b:g} s' for b in BUDGETS) + ' |\n')
        f.write('|---|---|---|' + '---|'*len(BUDGETS) + '\n')
        for row in table:
            f.write('| ' + ' | '.join(row) + ' |\n')


if __name__ == '__main__':
    main()
