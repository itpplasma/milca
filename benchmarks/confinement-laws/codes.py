"""Published laws in MILCA against the formulas of PROCESS and cfspopcon at equal arguments.

codes.py PROGRAM KNOWLEDGE PROCESS_CHECKOUT CFSPOPCON_CHECKOUT WORK_DIRECTORY > codes.md
PROGRAM: confinement_laws. The functions of PROCESS are taken out of its source file, the constants
of cfspopcon out of its table, so neither package has to be installed. All definitions of the
elongation get one value here: only the formulas are compared.
"""
import ast
import csv
import math
import random
import subprocess
import sys

POINTS = 200
# Ranges of the inputs, wider than one device. Density in m^-3
RANGE = dict(plasma_current=(0.3, 15), magnetic_field=(0.4, 12), density=(1e19, 3e20), heating_power=(0.5, 100),
             major_radius=(0.5, 7), aspect_ratio=(1.3, 6), elongation=(1.05, 2.5), triangularity_factor=(1.05, 1.6),
             ion_mass=(1, 2.5), safety_factor=(1.5, 8), rotational_transform=(0.3, 1.5))
PROCESS = [
    ('tau_ipb98y2', 'iter_ipb98y2'), ('tau_petty08', 'petty08'), ('tau_electrostatic_gyrobohm', 'ds03'),
    ('tau_itpa20', 'itpa20'), ('tau_itpa20_il', 'itpa20_il'), ('tau_nstx_geometry', 'menard_nstx'),
    ('tau_spherical_gyrobohm', 'nstx_gyro_bohm'), ('tau_l_thermal', 'iter_96p'), ('tau_iter89p', 'iter_89p'),
    ('tau_goldston', 'goldston'), ('tau_imode_cmod', 'hubbard_nominal'),
    ('tau_negative_triangularity', 'paz_soldan_nt'), ('tau_ohmic_linear', 'neo_alcator'),
    ('tau_iss95', 'iss95_stellarator'), ('tau_iss04', 'iss04_stellarator'), ('tau_lhd_law', 'sudo_et_al'),
    ('tau_lackner_gottardi', 'lackner_gottardi_stellarator')]
CFSPOPCON = [
    ('tau_ipb98y2', 'ITER98y2'), ('tau_electrostatic_gyrobohm', 'H_DS03'), ('tau_itpa20', 'ITPA20_STD5'),
    ('tau_itpa20_il', 'ITPA20_IL'), ('tau_l_thermal', 'ITER97L'), ('tau_iter89p', 'ITER89P'),
    ('tau_imode_cmod', 'IModey2'), ('tau_ohmic_linear', 'LOC')]
# Deviations above 1 % and what they come from. The factor turns the other formula into the one of MILCA
CAUSE = {
    ('tau_spherical_gyrobohm', 'PROCESS'): ('unit of the density, 1e20 instead of 1e19 m^-3', lambda r: 10**-0.05),
    ('tau_goldston', 'PROCESS'): ('mass factor (M/1.5)^0.5 added there', lambda r: (r['ion_mass']/1.5)**-0.5),
    ('tau_negative_triangularity', 'PROCESS'): (
        'size, shape and mass left out there',
        lambda r: r['major_radius']**1.97*r['elongation']**0.78*r['aspect_ratio']**-0.58*r['ion_mass']**0.19),
    ('tau_ohmic_linear', 'PROCESS'): ('elongation^0.5 left out there', lambda r: r['elongation']**0.5),
    ('tau_itpa20', 'PROCESS'): ('four digits there, two here', None),
    ('tau_itpa20_il', 'PROCESS'): ('four digits there, two here', None),
    ('tau_itpa20_il', 'cfspopcon'): ('density exponent 0.15 there, 0.147 here', lambda r: (r['density']/1e19)**-0.003),
    ('tau_lhd_law', 'PROCESS'): ('coefficient 0.17 at 1e20 m^-3 there, 0.034 at 1e19 m^-3 here', lambda r: 0.2*10**0.69),
    ('tau_imode_cmod', 'cfspopcon'): ('three digits of the thesis there, two of the paper here', None)}


class Root:
    """The one function of numpy that the formulas use besides exp and log."""
    sqrt, exp, log, pi = math.sqrt, math.exp, math.log, math.pi


def process_functions(path):
    tree = ast.parse(open(path + '/process/models/physics/confinement_time.py').read())
    wanted = {'_' + name + '_confinement_time' for _, name in PROCESS}
    found = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in wanted]
    names = {'np': Root}
    exec(compile(ast.Module(found, []), 'PROCESS', 'exec'), names)
    return {n.name: (names[n.name], [a.arg for a in n.args.args]) for n in found}


def process_arguments(r):
    return dict(cur_plasma_ma=r['plasma_current'], b_plasma_toroidal_on_axis=r['magnetic_field'],
                nd_plasma_electron_line_19=r['density']/1e19, nd_plasma_electron_line_20=r['density']/1e20,
                dene20=r['density']/1e20, p_plasma_loss_mw=r['heating_power'], rmajor=r['major_radius'],
                rminor=r['minor_radius'], aspect=r['aspect_ratio'], eps=1/r['aspect_ratio'], kappa=r['elongation'],
                kappa95=r['elongation'], kappa_ipb=r['elongation'], triang=r['triangularity_factor'] - 1,
                afuel=r['ion_mass'], aion=r['ion_mass'], qstar=r['safety_factor'],
                iotabar=r['rotational_transform'], q=r['rotational_transform'])


def cfspopcon_laws(path):
    """Two-level table of numbers, read without a YAML library"""
    laws, name = {}, None
    for line in open(path + '/cfspopcon/formulas/energy_confinement/energy_confinement_scalings.yaml'):
        text = line.split(' #')[0].rstrip()
        if text and not text[0].isspace() and text.endswith(':'):
            name = text[:-1]
            laws[name] = {}
        elif text.startswith('    ') and ('_alpha:' in text or text.strip().startswith('constant:')):
            key, value = text.split(':')
            laws[name][key.strip()] = float(value)
    return laws


def cfspopcon_value(c, r):
    base = dict(mass_ratio=r['ion_mass'], field_on_axis=r['magnetic_field'], plasma_current=r['plasma_current'],
                input_power=r['heating_power'], major_radius=r['major_radius'], triangularity=r['triangularity_factor'],
                inverse_aspect_ratio=1/r['aspect_ratio'], areal_elongation=r['elongation'],
                separatrix_elongation=r['elongation'], average_density=r['density']/1e19, qstar=r['safety_factor'])
    return c['constant']*math.prod(base[k]**c[k + '_alpha'] for k in base)


def main():
    program, knowledge, process, cfspopcon, work = sys.argv[1:]
    draw = random.Random(1)
    rows = []
    for _ in range(POINTS):
        r = {k: math.exp(draw.uniform(math.log(a), math.log(b))) for k, (a, b) in RANGE.items()}
        r['minor_radius'] = r['major_radius']/r['aspect_ratio']
        rows.append({k: float('%.10g' % v) for k, v in r.items()})
    with open(work + '/points.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, rows[0], lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    laws = list(dict.fromkeys(x[0] for x in PROCESS + CFSPOPCON))
    text = subprocess.run([program, work + '/points.csv', knowledge] + laws, check=True, capture_output=True, text=True)
    own = {(v['law'], int(v['row']) - 1): float(v['value']) for v in csv.DictReader(text.stdout.splitlines())}
    print('| Law | Code | Formula there | MILCA over code, median | Smallest | Largest | Cause of a deviation above 1 % | Left after it |')
    print('|---|---|---|---|---|---|---|---|')

    def line(law, code, name, value):
        ratio = sorted(own[law, i]/value(r) for i, r in enumerate(rows))
        ok = max(abs(ratio[0] - 1), abs(ratio[-1] - 1)) <= 0.01
        cause, factor = CAUSE.get((law, code), ('', None))
        if not ok and not cause:
            sys.exit('%s: deviation from %s is not explained' % (law, code))
        left = ''
        if factor:
            left = '%.4f' % max(abs(own[law, i]/value(r)/factor(r) - 1) for i, r in enumerate(rows))
        print('| `%s` | %s | `%s` | %.4f | %.4f | %.4f | %s | %s |' % (
            law, code, name, ratio[len(ratio)//2], ratio[0], ratio[-1], cause, left))

    functions = process_functions(process)
    for law, name in PROCESS:
        f, arguments = functions['_' + name + '_confinement_time']
        line(law, 'PROCESS', name, lambda r: f(*[process_arguments(r)[a] for a in arguments]))
    table = cfspopcon_laws(cfspopcon)
    for law, name in CFSPOPCON:
        line(law, 'cfspopcon', name, lambda r: cfspopcon_value(table[name], r))


main()
