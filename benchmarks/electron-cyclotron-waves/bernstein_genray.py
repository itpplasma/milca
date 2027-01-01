"""Bernstein ray behind the cut-off: MILCA against GENRAY on one analytic equilibrium (README.md).

Usage: bernstein_genray.py EC_HEATING GENRAY_DIRECTORY XGENRAY WORK_DIRECTORY
GENRAY_DIRECTORY holds the sources with the regression test 10, whose namelist is the base of the input.
"""
import os, re, subprocess, sys
import numpy as np
import netCDF4
from scipy.optimize import newton
from scipy.special import ive, wofz

FREQUENCY, LAUNCH = 18e9, 1.4
CHARGE, MASS, VACUUM, LIGHT = 1.602176634e-19, 9.1093837139e-31, 8.8541878188e-12, 299792458.0
OMEGA = 2*np.pi*FREQUENCY
WAVE = OMEGA/LIGHT
RHO = np.linspace(0, 1, 101)
density = lambda r: 1e19*(1 - 0.98*r**2)
temperature = lambda r: 1e3*(1 - 0.95*r**2)


def equilibrium(path, r0=1.0, a=0.25, kappa=1.4, b0=0.6, q0=1.2, n=129):
    """G-EQDSK file of the Solov'ev equilibrium psi = c (R^2 Z^2 + kappa^2 (R^2 - R0^2)^2/4), F constant"""
    c = b0/(2*r0**2*q0*kappa)
    flux = lambda r, z: c*(r**2*z**2 + kappa**2/4*(r**2 - r0**2)**2)
    edge, x = flux(r0 + a, 0.0), np.linspace(0, 1, n)
    left, wide, high = 0.5, 1.0, 1.1
    r, z = left + wide*x, high*(x - 0.5)
    slope = -2*c*(1 + kappa**2)/(4e-7*np.pi)

    def curve(y, t):
        s = 2*np.sqrt(edge*y/c)/kappa
        rr = np.sqrt(r0**2 + s*np.cos(t))
        zz = kappa*s/2*np.sin(t)/rr
        dr = -s*np.sin(t)/(2*rr)
        return rr, zz, dr, kappa*s/2*(np.cos(t)/rr - np.sin(t)*dr/rr**2)

    def safety(y):
        rr, zz, dr, dz = curve(max(y, 1e-6), (np.arange(4000) + 0.5)*2*np.pi/4000)
        field = np.hypot(c*(2*rr*zz**2 + kappa**2*rr*(rr**2 - r0**2)), 2*c*rr**2*zz)/rr
        return r0*b0*np.mean(np.hypot(dr, dz)/(rr**2*field))

    rb, zb, _, dz = curve(1.0, np.linspace(0, 2*np.pi, 181))
    current = -slope*np.trapezoid(rb**2/2, zb)
    wall = [[0.52, -0.5], [1.48, -0.5], [1.48, 0.5], [0.52, 0.5], [0.52, -0.5]]
    with open(path, 'w') as f:
        def write(v):
            v = np.ravel(v)
            for i in range(0, len(v), 5):
                f.write(''.join('%16.9E' % y for y in v[i:i + 5]) + '\n')
        f.write('  SOLOVEV   ANALYTIC    EQUILIBRIUM'.ljust(48) + '%4d%4d%4d\n' % (0, n, n))
        write([wide, high, r0, left, 0, r0, 0, 0, edge, b0, current, 0, 0, r0, 0, 0, 0, edge, 0, 0])
        for v in (np.full(n, r0*b0), slope*edge*(x - 1), np.zeros(n), np.full(n, slope),
                  flux(r[None, :], z[:, None]), [safety(y) for y in x]):
            write(v)
        f.write('%5d%5d\n' % (len(rb), 5))
        write(np.c_[rb, zb])
        write(wall)


def milca(program, toroidal, poloidal, charge=0):
    with open('milca.nml', 'w') as f:
        f.write(f"""&heating
  equilibrium = 'solovev.geqdsk', mode = 'O', frequency = {FREQUENCY}, bernstein = .true., ray = 'milca.ray'
  launcher = {LAUNCH}, 0.0, 0.0, toroidal_angle = {toroidal}, poloidal_angle = {poloidal}
  density = {', '.join('%.8g' % v for v in density(RHO[::5]))}
  {f'effective_charge = {charge}' if charge else ''}
  temperature = {', '.join('%.8g' % v for v in temperature(RHO[::5]))}
/
""")
    out = subprocess.run([program, 'milca.nml'], capture_output=True, text=True, check=True).stdout
    value = lambda name: float(re.search(re.escape(name) + r'\s+(\S+)', out)[1])
    a = np.loadtxt('milca.ray')
    lost = -np.diff(np.exp(-a[:, 8]))
    middle = lambda q: ((q[1:] + q[:-1])/2*lost).sum()/lost.sum()
    current = value('driven current [kA]')/value('Bernstein absorbed') if charge else 0
    return dict(current=current, converted=value('converted'), r=middle(np.hypot(a[:, 0], a[:, 1])), z=middle(a[:, 2]),
                rho=middle(a[:, 6]), par=value('N along B, absorbed'), x=a[:, :3])


def genray(source, program, toroidal, poloidal, absorption, error='1.d-5', derivative=2, drive=3, adjoint=''):
    """Same file, profiles and launcher. GENRAY follows the slow X wave through the upper hybrid layer"""
    with open(os.path.join(source, '00_Genray_Regression_Tests', 'genray.in_test10')) as f:
        text = f.read()

    def put(name, value):
        nonlocal text
        text, n = re.subn(r'(?m)^(\s*' + re.escape(name) + r')\s*=[^\n]*', lambda m: f'{m[1]}= {value}', text, count=1)
        assert n == 1, name

    def block(name, body):
        nonlocal text
        text, n = re.subn(r'(?ms)^ *&' + name + r'\b.*?^ *&end', lambda m: f' &{name}\n{body}\n &end', text)
        assert n == 1, name

    for name, value in dict(eqdskin='"solovev.geqdsk"', psifactr='0.99d0', frqncy='%.6e' % FREQUENCY,
                            iabsorp=absorption, prmt4=error, idif=derivative, ieffic=drive, ndens=len(RHO), i_ox=2,
                            eps_xe=0.05, powtot='1.0d6', rst=LAUNCH, zst=0.0, phist='0.d0', raypatt="'genray'",
                            na1=0, na2=0).items():
        put(name, value)
    text = re.sub(r'(?m)^ *betast\( *1\).*', f' betast(1)={poloidal}', text, count=1)
    text = re.sub(r'(?m)^ *alfast\( *1\).*', f' alfast(1)={180 - toroidal}\n alpha1(1)=0.d0\n alpha2(1)=0.d0', text, count=1)
    lines = lambda v: ' prof=\n' + '\n'.join('%.10e' % x for x in v)
    block('dentab', lines(density(RHO)))
    block('temtab', lines(temperature(RHO)/1e3))
    for name, key, value in (('tpoptab', 'prof', '1.0'), ('vflowtab', 'prof', '0.0'), ('zeftab', 'zeff1', '1.0')):
        block(name, f' {key}={len(RHO)}*{value}')
    with open('genray.in', 'w') as f:
        f.write(text + adjoint)
    with open('genray.log', 'w') as f:
        subprocess.run([program], stdout=f, stderr=f, timeout=600)
    with netCDF4.Dataset('genray.nc') as n:
        k = int(n['nrayelt'][0])
        g = {v: np.array(n[v][0, :k]) for v in ('wr', 'wz', 'wphi', 'spsi', 'wnpar', 'wnper', 'delpwr', 'ws',
             'sbtot', 'sb_r', 'sb_z', 'sb_phi', 'vgr_r', 'vgr_z', 'vgr_phi', 'salphal')}
        g['converted'] = float(n['transm_ox'][0])
        # A over erg/s, without what GENRAY books at the conversion, far outside of the Bernstein wave
        inside = np.array(n['rho_bin_center'][:]) < 0.5
        g['current'] = float((np.array(n['s_cur_den_toroidal'][:])*n['binarea'][:])[inside].sum())*1e10
        g['outside'] = float(n['toroidal_cur_total'][...])*1e10 - g['current']
    return g


def electrostatic(perp, par, x, y, u):
    b, w = perp**2*u/(2*y*y), abs(par)*np.sqrt(u)
    n = np.arange(-60, 61)
    s = (ive(n, b)*np.exp(abs(np.real(b)) - b)*1j*np.sqrt(np.pi)*wofz((1 - n*y)/w)).sum()
    return (perp**2 + par**2 + 2*x/u*(1 + s/w))/perp**2


def electromagnetic(perp, par, x, y, u):
    """Determinant with the hot tensor of a Maxwellian (Stix 1992, equation 10-57), electrons alone"""
    o, w, b, par = -y, abs(par)*np.sqrt(u), perp**2*u/(2*y*y), abs(par)
    n = np.arange(-40, 41)
    scaled = lambda k: ive(k, b)*np.exp(abs(np.real(b)) - b)
    i, slope, z = scaled(n), (scaled(n - 1) + scaled(n + 1))/2, (1 - n*o)/w
    a = 1j*np.sqrt(np.pi)*wofz(z)
    a, c = a/w, (1 + z*a)/par
    xx, xy = (n*n*i/b*a).sum(), (-1j*n*(i - slope)*a).sum()
    yy = ((n*n*i/b + 2*b*(i - slope))*a).sum()
    xz, yz = (perp/o*n*i/b*c).sum(), (1j*perp/o*(i - slope)*c).sum()
    zz = (2*(1 - n*o)/(par*u)*i*c).sum()
    m = np.array([[1 + x*xx - par**2, x*xy, x*xz + perp*par], [-x*xy, 1 + x*yy - perp**2 - par**2, x*yz],
                  [x*xz + perp*par, -x*yz, 1 + x*zz - perp**2]])
    return np.linalg.det(m)/perp**4


def own_damping(g):
    """Steps of the Bernstein wave, damping per poloidal length [1/cm] of GENRAY and of both roots"""
    hot = np.where(g['wnper'] > 5)[0]
    b = np.array([g['sb_r'], g['sb_z'], g['sb_phi']])
    v = np.array([g['vgr_r'], g['vgr_z'], g['vgr_phi']])
    across = np.linalg.norm(np.cross(v.T, b.T), axis=1)/np.linalg.norm(b, axis=0)
    share = across/np.hypot(v[0], v[1])
    x = density(g['spsi'])*CHARGE**2/(VACUUM*MASS*OMEGA**2)
    y, u = CHARGE*g['sbtot']*1e-4/(MASS*OMEGA), 2*temperature(g['spsi'])*CHARGE/(MASS*LIGHT**2)
    rate = np.zeros((2, len(hot)))
    for k, i in enumerate(hot):
        if abs((1 - y[i])/(g['wnpar'][i]*np.sqrt(u[i]))) > 5:
            continue
        guess = g['wnper'][i] + 0j
        for j, equation in enumerate((electrostatic, electromagnetic)):
            guess = newton(equation, guess, args=(g['wnpar'][i], x[i], y[i], u[i]), x1=guess*1.001 - 0.001j, maxiter=100)
            rate[j, k] = 2*WAVE/100*abs(guess.imag)*share[i]
    return hot, rate


def centre(g, hot, power):
    lost = -np.diff(power)
    middle = lambda q: ((q[hot][1:] + q[hot][:-1])/2*lost).sum()/lost.sum()
    return middle(g['wr'])/100, middle(g['wz'])/100, middle(g['spsi']), middle(g['wnpar'])


def distance(points, line):
    a, d = line[:-1], np.diff(line, axis=0)
    t = lambda p: np.clip(((p - a)*d).sum(1)/np.maximum((d*d).sum(1), 1e-30), 0, 1)[:, None]
    return max(np.sqrt(((a + t(p)*d - p)**2).sum(1)).min() for p in points)


def row(name, converted, c, rest=''):
    print(f'| {name} | {converted:.4f} | {c[0]:.4f} | {c[1]:.4f} | {c[2]:.4f} | {c[3]:.4f} | {rest}')


def main():
    program, source, other = (os.path.abspath(p) for p in sys.argv[1:4])
    os.makedirs(sys.argv[4], exist_ok=True)
    os.chdir(sys.argv[4])
    equilibrium('solovev.geqdsk')
    for toroidal, poloidal in ((-33, 8), (-35, 5), (-30, 5), (-35, 10)):
        print(f'\nangles {toroidal}, {poloidal}\n\n| | converted | R | Z | rho | N_par | |\n|---|---|---|---|---|---|---|')
        m = milca(program, toroidal, poloidal)
        row('MILCA', m['converted'], (m['r'], m['z'], m['rho'], m['par']))
        for absorption, label in ((4, 'not relativistic'), (6, 'relativistic')):
            g = genray(source, other, toroidal, poloidal, absorption)
            hot, rate = own_damping(g)
            row(f'GENRAY, {label}', g['converted'], centre(g, hot, g['delpwr'][hot]),
                f"power after the conversion {g['delpwr'][hot[0]]/g['delpwr'][0]:.4f} |")
            if absorption == 4:
                step = np.diff(g['ws'][hot])
                depth = np.r_[0, np.cumsum((rate[:, 1:] + rate[:, :-1])[0]/2*step)]
                x = np.c_[g['wr']*np.cos(g['wphi']), g['wr']*np.sin(g['wphi']), g['wz']][hot]/100
                row('GENRAY ray, exact root, not relativistic', g['converted'], centre(g, hot, np.exp(-depth)),
                    f'largest distance of the rays {distance(x[depth < 4], m["x"]):.4f} m |')
                used = (g['delpwr'][hot] < 0.999*g['delpwr'][hot[0]]) & (rate[0] > 0)
                ratio = g['salphal'][hot][used]/rate[0][used]
                print(f'\ndamping of GENRAY over the electrostatic root {ratio.min():.1f} to {ratio.max():.1f}, '
                      f'electrostatic over electromagnetic root - 1 at most {abs(rate[0]/np.maximum(rate[1], 1e-300) - 1)[used].max():.4f}\n')
    print('\nGENRAY with other numerical settings at -33, 8, absorption option 6')
    for error, derivative in (('1.d-5', 2), ('1.d-6', 2), ('1.d-5', 1)):
        g = genray(source, other, -33, 8, 6, error, derivative)
        hot = np.where(g['wnper'] > 5)[0]
        row(f'{error}, {derivative}', g['converted'], centre(g, hot, g['delpwr'][hot]))


if __name__ == '__main__':
    main()
