"""Driven current in the ITER cases of Prater et al., Nucl. Fusion 48 (2008) 035006: MILCA against GENRAY (README.md).

Usage: current_iter.py EC_HEATING BENCHMARK_DRIVE_RESPONSE GENRAY_DIRECTORY XGENRAY WORK_DIRECTORY
GENRAY_DIRECTORY holds the sources with the regression tests, whose namelists and G-EQDSK files are the input of both codes.
"""
import itertools, math, os, re, shutil, subprocess, sys
import numpy as np
import netCDF4

CASES = (('central', 'EC_ITER_Central_CD', 'equilib.dat_EC_ITER_Central_CD', 'equilib.dat'),
         ('q = 3/2', 'CANONICAL_2004_ITER_TEST_one_ray', 'g521022.01000', 'g521022.01000'))
ADJOINT = """ &adj_nml
 i_adj=1, npsi0=52, nthp0=1000, nmax_chi=400, imax_chi=400, lmax_chi=21, tmax=300, t=1.d0, ze=1.d0
 umax=10.d0, dt=1.d0, alpha=0.55d0, rho_=1, aerrmx=1.d-5, rerrmx=2.d-6, n_harm_adj_min=1, n_harm_adj_max=1
 n_relt_intgr_adj=200, i_resonance_curve_integration_method_adj=4, epsi_adj=1.d-5
 i_calculate_or_read_adj_function=1
 &end
"""
MODELS = (('Lin-Liu', 4, 0), ('Lin-Liu, momentum conserved', 4, 1), ('adjoint', 6, 1))


def plain(path):
    with open(path) as f:
        return re.sub(r'(?m)^\s*!.*\n', '', f.read())


def number(text, name):
    """The files write exponents as 1.0d0 and as 1.0+00"""
    value = re.search(r'(?m)^\s*' + name + r'\s*=\s*([^\s!,]+)', text)[1].lower().replace('d', 'e')
    return float(re.sub(r'(?<=[\d.])([-+]\d+)$', r'e\1', value))


def table(text, block):
    body = re.search(r'(?s)&' + block + r'\b.*?&end', text)[0].split('=', 1)[1]
    return np.array([float(v.lower().replace('d', 'e')) for v in re.findall(r'[-+]?\d[\d.]*(?:[eEdD][-+]?\d+)?', body)])


def milca(program, text, equilibrium):
    polar, around = (math.radians(number(text, k)) for k in ('betast', 'alfast'))
    d = (math.sin(polar)*math.cos(around), math.sin(polar)*math.sin(around), math.cos(polar))
    density, temperature, charge = (table(text, k) for k in ('dentab', 'temtab', 'zeftab'))
    row = lambda v: ', '.join('%.8g' % x for x in v)
    with open('milca.nml', 'w') as f:
        f.write(f"""&heating
  equilibrium = '{equilibrium}', mode = 'O', frequency = {number(text, 'frqncy')*1e9}, shells = 100, ray = 'milca.ray'
  launcher = {number(text, 'rst')}, 0.0, {number(text, 'zst')}
  toroidal_angle = {math.degrees(math.atan2(d[1], -d[0]))}, poloidal_angle = {math.degrees(math.asin(d[2]))}
  density = {row(density*1e19)}
  temperature = {row(temperature*1e3)}
  effective_charge = {row(charge)}
/
""")
    out = subprocess.run([program, 'milca.nml'], capture_output=True, text=True, check=True).stdout
    a = np.loadtxt('milca.ray')
    lost = -np.diff(np.exp(-a[:, 8]))
    middle = lambda q: ((q[1:] + q[:-1])/2*lost).sum()/lost.sum()
    return dict(current=float(re.search(r'driven current \[kA\]\s+(\S+)', out)[1]), rho=middle(a[:, 6]),
                r=middle(np.hypot(a[:, 0], a[:, 1])), z=middle(a[:, 2]), b=middle(a[:, 7]))


def genray(program, text, kind, conserve, equilibrium, name):
    os.makedirs(name, exist_ok=True)
    shutil.copy(equilibrium, name)
    text = re.sub(r'(?m)^\s*ieffic(_mom_cons)?\s*=.*\n', '', text)
    text = re.sub(r'(?ms)^\s*&adj_nml\b.*?&end *\n?', '', text)
    text = re.sub(r'(?m)^(\s*indexrho\s*=)', f' ieffic={kind}\n ieffic_mom_cons={conserve}\n\\1', text, count=1)
    if kind == 6:
        text += ADJOINT
    with open(f'{name}/genray.dat', 'w') as f:
        f.write(text)
    with open(f'{name}/log', 'w') as f:
        subprocess.run([program], cwd=name, stdout=f, stderr=f, timeout=900)
    with netCDF4.Dataset(f'{name}/genray.nc') as n:
        k = int(n['nrayelt'][0])
        lost = -np.diff(np.array(n['delpwr'][0, :k]))
        middle = lambda v: float(((v[1:] + v[:-1])/2*lost).sum()/lost.sum())
        g = {key: middle(np.array(n[v][0, :k])) for key, v in
             dict(rho='spsi', r='wr', z='wz', b='sbtot', n='sene', t='ste').items()}
        power = float(n['delpwr'][0, 0])
        g['current'] = float(n['toroidal_cur_total'][...])/power*1e7/1e3*1e6
    # Coulomb logarithms of both codes, density in cm^-3 and temperature in eV
    x = math.log(math.sqrt(g['n'])/(1e3*g['t']))
    g['logarithm'], g['ours'] = 24 - x, 31.3 - math.log(1e3) - x
    return g


def values(f, n):
    found = []
    while len(found) < n:
        found += f.readline().split()
    return np.array(found, float)


def response(program, name, rho):
    """Function of GENRAY over that of MILCA at the surface next to rho. GENRAY: units of the thermal
    momentum, weight dl/B of the points along the field, pitch at the smallest field"""
    with open(f'{name}/adjinp') as f, open(f'{name}/adjout') as a:
        nt, ns = map(int, f.readline().split())
        ends = values(f, 2)
        values(f, nt + 1), values(f, nt)
        next(a), next(a)
        best = None
        for _ in range(ns):
            psi, dl, b, _ = values(f, 1)[0], values(f, nt), values(f, nt), values(f, 3)
            values(a, 3)
            nm, im = map(int, a.readline().split()[:2])
            head = values(a, 5)
            values(a, 8), values(a, 3), values(a, 3)
            u = values(a, nm)
            values(a, nm + 1)
            pitch = values(a, im)
            values(a, im + 1), values(a, im), values(a, nm)
            label = math.sqrt(abs((psi - ends[1])/(ends[0] - ends[1])))
            if best is None or abs(label - rho) < abs(best[0] - rho):
                best = label, dl, b, head, u, pitch, values(a, im*nm).reshape(nm, im)
            else:
                for _ in itertools.islice(a, -(-im*nm//5)):
                    pass
    label, dl, b, head, u, pitch, chi = best
    theta, weight = head[0]/head[1], dl/b
    at = [(int(np.argmin(abs(u - k))), j) for k in range(1, 7) for j in range(0, int(0.75*len(pitch)), len(pitch)//8)]
    lines = [b, weight, [u[i]*math.sqrt(theta) for i, _ in at], [math.sin(pitch[j])**2*b.max()/b.min() for _, j in at]]
    text = '%d %d %d %r %r\n' % (len(b), len(at), 3, float(theta), float(head[3])) + \
        '\n'.join(' '.join('%.15g' % x for x in v) for v in lines) + '\n'
    out = subprocess.run([program], input=text, capture_output=True, text=True, check=True).stdout
    ratio = np.array([chi[i, j] for i, j in at])*theta**2*weight.sum()/np.array(out.split(), float)
    return label, b.max()/b.min(), ratio.min(), ratio.max()


def main():
    ours, kernel, source, program, work = (os.path.abspath(v) for v in sys.argv[1:])
    os.makedirs(work, exist_ok=True)
    os.chdir(work)
    print('case, code: current [kA/MW], the same with the Coulomb logarithm of MILCA, means over the absorbed power rho, R, Z [m], B [T]')
    for name, case, file, called in CASES:
        folder = os.path.join(source, '00_Genray_Regression_Tests')
        shutil.copy(os.path.join(folder, file), called)
        text = plain(os.path.join(folder, 'genray.dat_' + case))
        m = milca(ours, text, called)
        print('%-8s %-28s %7.3f %7s  %.4f %.4f %.4f %.4f' % (name, 'MILCA', m['current'], '', m['rho'], m['r'], m['z'], m['b']))
        for k, (label, kind, conserve) in enumerate(MODELS):
            folder = '%s-%d' % (case, k)
            g = genray(program, text, kind, conserve, called, folder)
            print('%-8s %-28s %7.3f %7.3f  %.4f %.4f %.4f %.4f' % (name, label, g['current'], g['current']*g['logarithm']/g['ours'],
                  g['rho'], g['r']/100, g['z']/100, abs(g['b'])/1e4))
        print('%-8s response of GENRAY over MILCA at root of the poloidal flux %.3f, Bmax/Bmin %.3f: %.4f to %.4f' % (
            (name,) + response(kernel, folder, m['rho'])))


if __name__ == '__main__':
    main()
