"""Shares of the free-boundary divertor cases (docs/edge-divertor.md, Checks).

Usage: edge_divertor_gs_shares.py OUTPUT_DIR. Reads <case>_summary.csv of
X01-GS, X05-GS and X06-GS and requires particle balance to round-off,
for X06-GS an inner and an outer target share above 5 % of the
source and an outer share above the inner, and for X05-GS
an inner share above 5 %. Exit status 1 on a failed check.
"""
import csv
import sys


def summary(directory, case):
    with open('%s/%s_summary.csv' % (directory, case)) as f:
        return {r['quantity']: (float(r['value']), float(r['error'])) for r in csv.DictReader(f)}


def main():
    out = sys.argv[1]
    s = {c: summary(out, c) for c in ('X01-GS', 'X05-GS', 'X06-GS')}
    failed = []

    def require(ok, what):
        print(('ok    ' if ok else 'FAIL  ') + what)
        if not ok:
            failed.append(what)

    for c, v in s.items():
        shares = ', '.join('%s %.3f' % (k[9:], v[k][0]) for k in v if k.startswith('fraction_'))
        print('%s: %s' % (c, shares))
        require(abs(v['particle_balance'][0]) < 1e-12,
                '%s particle balance %.1e' % (c, v['particle_balance'][0]))
    v = s['X06-GS']
    require(v['fraction_target_inner'][0] > 0.05, 'X06-GS inner target above 5 %')
    require(v['fraction_target_outer'][0] > 0.05, 'X06-GS outer target above 5 %')
    require(v['fraction_target_outer'][0] > v['fraction_target_inner'][0],
            'X06-GS outer target above its inner target')
    require(s['X05-GS']['fraction_target_inner'][0] > 0.05, 'X05-GS inner target above 5 %')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
