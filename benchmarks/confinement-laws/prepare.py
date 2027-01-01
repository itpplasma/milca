"""Rows of the public tokamak databases as inputs of the program confinement_laws.

prepare.py DB5.2.3.csv STD5.csv OUTPUT_DIRECTORY [nt_scaling_shotlist.csv]

Writes one table per definition of power, energy and elongation, since a law holds only for its own:
  volume.csv   H-modes of the standard set: thermal energy, loss power without lost fast ions, elongation V/(2 pi^2 a^2 R)
  area.csv     the same rows with the elongation area/(pi a^2), the column KAPPAA to which the laws of this set were fitted
  spherical.csv, spherical-area.csv   all H-modes of NSTX, MAST and START with either elongation, volume or area/(pi a^2)
  nt.csv       negative triangularity in DIII-D: thermal energy, injected and ohmic power, area elongation
  lmode.csv    L-modes: thermal energy, loss power without lost fast ions, elongation of the axes
  total.csv    L-modes: total energy, loss power with lost fast ions, elongation of the axes
  ohmic.csv    ohmic phases: total energy, ohmic power minus dW/dt, elongation of the axes
"""
import csv
import math
import sys

COLUMNS = ['device', 'shot', 'group', 'measured', 'check', 'plasma_current', 'magnetic_field', 'density',
           'heating_power', 'major_radius', 'minor_radius', 'aspect_ratio', 'elongation', 'triangularity_factor',
           'ion_mass', 'safety_factor', 'shaping_factor']


def number(row, name):
    try:
        x = abs(float(row[name]))
    except ValueError:
        return 0.0
    return x if math.isfinite(x) and x < 1e30 else 0.0


def entry(row, tau, power, kappa, check, group=''):
    get = lambda name: number(row, name)
    a, big, current, field = get('AMIN'), get('RGEO'), get('IP')/1e6, get('BT')
    out = dict(device=row['TOK'].strip(), shot=row['SHOT'].strip(), group=group, measured=get(tau)*(get('TAUC92') or 1),
               plasma_current=current, magnetic_field=field, density=get('NEL'), heating_power=get(power)/1e6,
               major_radius=big, minor_radius=a, elongation=get(kappa), ion_mass=get('MEFF'), safety_factor=get('Q95'),
               check=0.0, aspect_ratio=0.0, shaping_factor=0.0, triangularity_factor=0.0)
    if a > 0 and big > 0:
        out['aspect_ratio'] = big/a
        if min(current, out['elongation'], field) > 0:
            cylinder = 5*a*a*field*out['elongation']/(big*current)
            out['shaping_factor'] = get('Q95')/cylinder
    if row['DELTA'].strip():
        out['triangularity_factor'] = 1 + get('DELTA')
    # Law value behind the enhancement factor that the database stores
    if get(check) > 0:
        out['check'] = out['measured']/get(check)
    return out


def write(path, rows):
    rows = [r for r in rows if r['measured'] > 0]
    with open(path, 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(COLUMNS)
        for r in rows:
            w.writerow([r[c] if isinstance(r[c], str) else '%.8g' % r[c] for c in COLUMNS])
    print(path, len(rows))


def main():
    table = list(csv.DictReader(open(sys.argv[1], encoding='latin1')))
    standard = list(csv.DictReader(open(sys.argv[2], encoding='latin1')))
    out = sys.argv[3]
    for name, kappa in (('volume', 'KAREA'), ('area', 'KAPPAA')):
        rows = []
        for s in standard:
            r = table[int(s['IND']) - 1]
            if r['TOK'].strip() != s['TOK'].strip():
                sys.exit('STD5 does not point into this table')
            rows.append(entry(r, 'TAUTH', 'PLTH', kappa, 'HIPB98Y2'))
            rows[-1]['measured'] = float(s['TAUTH'])
            # DELTA1 is 1 + triangularity, and 1 where it is not known
            rows[-1]['triangularity_factor'] = float(s['DELTA1'])
        write(out + '/' + name + '.csv', rows)
    for name, kappa in (('spherical', 'KAREA'), ('spherical-area', 'KAPPAA')):
        write(out + '/' + name + '.csv', [
            e for e in (entry(r, 'TAUTH', 'PLTH', kappa, 'HIPB98Y2') for r in table
                        if r['TOK'].strip() in ('NSTX', 'MAST', 'START') and r['PHASE'].strip().startswith('H'))
            if min(e['ion_mass'], e['density'], e['heating_power'], e['elongation']) > 0])
    low = [r for r in table if r['PHASE'].strip() == 'L']
    write(out + '/lmode.csv', [entry(r, 'TAUTH', 'PLTH', 'KAPPA', 'HITERL96') for r in low])
    write(out + '/total.csv', [entry(r, 'TAUTOT', 'PL', 'KAPPA', 'H89') for r in low])
    rows = []
    for r in table:
        if r['PHASE'].strip() != 'OHM':
            continue
        e = entry(r, 'TAUTOT', 'PL', 'KAPPA', 'H89', r['CONFIG'].strip())
        if 'LIM' in e['group'].upper() or e['group'].upper() in ('IW', 'OW', 'TOP', 'BOT'):
            e['group'] = 'limiter'
        # The linear law is stated with the cylindrical safety factor in limiter plasmas
        if e['group'] == 'limiter' and min(e['plasma_current'], e['major_radius']) > 0:
            e['safety_factor'] = 5*e['minor_radius']**2*e['magnetic_field']/(e['major_radius']*e['plasma_current']) \
                * (1 + e['elongation']**2)/2
        rows.append(e)
    write(out + '/ohmic.csv', rows)
    if len(sys.argv) > 4:
        # Selection of Lunia 2025: stationary, beam heated, quiet, below the Greenwald density
        rows = []
        for r in csv.DictReader(open(sys.argv[4])):
            get = lambda name: number(r, name)
            a, big, current = get('aminor'), get('rsurf'), get('ip')/1e6
            tinj = float(r['tinj'] or 'nan')
            if not (r['wdot'] and r['wmhd'] and r['wfast'] and r['vsurf'] and get('wdot') <= 0.15e6 and tinj >= 0.1 and r['n2rms'] and get('n2rms') <= 5):
                continue
            if get('density')*1e6/1e20 >= current/(math.pi*a*a):
                continue
            beams = get('pinj')*1e3 or get('pnbi')
            power = beams + float(r['vsurf'])*float(r['ip']) + float(r['echpwrc'])
            energy = float(r['wmhd']) - float(r['wfast'])
            rows.append(dict(device='DIII-D', shot=r['shotnum'], group='', measured=energy/(get('ptot') - float(r['wdot'])),
                             check=0.0, plasma_current=current, magnetic_field=get('bcentr'), density=get('density')*1e6,
                             heating_power=power/1e6, major_radius=big, minor_radius=a, aspect_ratio=big/a,
                             elongation=get('area')/(math.pi*a*a), triangularity_factor=0.0, ion_mass=2.0,
                             safety_factor=get('q95'), shaping_factor=0.0))
        write(out + '/nt.csv', rows)


main()
