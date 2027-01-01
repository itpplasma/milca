"""Laws without a fitted factor at the published cases of stellarator.csv (table 4 of 10.1088/1741-4326/ac0cbb).

stellarator.py stellarator.csv VALUES.csv
"""
import csv
import sys

rows = list(csv.DictReader(open(sys.argv[1])))
print('| Law | Case | Measured [ms] | Law [ms] | Law over the middle of the measured range |')
print('|---|---|---|---|---|')
for v in csv.DictReader(open(sys.argv[2])):
    r = rows[int(v['row']) - 1]
    low, high, tau = 1e3*float(r['measured']), 1e3*float(r['measured_high']), 1e3*float(v['value'])
    print('| `%s` | %s | %.0f to %.0f | %.0f | %.2f |' % (v['law'].split('+')[0], r['case'], low, high, tau,
                                                      2*tau/(low + high)))
