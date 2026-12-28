"""Profiles of ITER with global nonlinear gyrokinetics (GENE-Tango), read from the vector graphics of arXiv:2511.03336.

    python iter_gene.py PDF > iter-gene.txt     # input table of profile_transport: Figs. 1 to 4
    python iter_gene.py compare OUTPUT...       # beside Fig. 7

PDF: https://arxiv.org/pdf/2511.03336. Needs numpy and pymupdf. The contours of Fig. 4 give the area A inside a surface.
rho = (A/A_edge)^(1/2), exact for a uniform toroidal field.
"""
import sys

import numpy as np
import pymupdf

MAJOR = 6.2


def number(text):
    try:
        return float(text)
    except ValueError:
        return None


def panel(page, x0, x1, y1, xs, ys):
    """Linear maps of the axes: xs, ys are two values printed at the axes of the panel at x0 < x < x1 above y1."""
    words = [((w[0] + w[2])/2, (w[1] + w[3])/2, number(w[4])) for w in page.get_text('words')]
    bottom = [w for w in words if x0 < w[0] < x1 and abs(w[1] - y1) < 4]
    left = [w for w in words if x0 - 15 < w[0] < x0 + 4 and y1 - 130 < w[1] < y1 - 2]
    a, b = (min((w for w in bottom if w[2] == v), key=lambda w: abs(w[0] - x0) if v == xs[0] else abs(w[0] - x1))[0]
            for v in xs)
    c, d = (next(w[1] for w in left if w[2] == v) for v in ys)
    return lambda x, y: (xs[0] + (x - a)*(xs[1] - xs[0])/(b - a), ys[0] + (y - c)*(ys[1] - ys[0])/(d - c))


def curve(page, frame, axes, colour):
    """Longest path of the colour in the frame (x0, y0, x1, y1)."""
    best = None
    for path in page.get_drawings():
        r = path['rect']
        if path['type'] == 's' and path['color'] and np.allclose(path['color'], colour, atol=0.01) and len(path['items']) > 25 \
                and r.x0 > frame[0] and r.x1 < frame[2] and r.y0 > frame[1] and r.y1 < frame[3] \
                and (best is None or len(path['items']) > len(best)):
            best = path['items']
    points = np.array([axes(*p) for item in best for p in (item[1], item[-1])])
    x, first = np.unique(points[:, 0], return_index=True)
    return lambda rho: np.interp(rho, x, points[first, 1])


BLACK = (0, 0, 0)


def surfaces(page):
    """rho, minor radius and area of the initial flux surfaces of Fig. 4 [m]"""
    axes = panel(page, 95, 255, 409, (2, 10), (-3, 3))
    sizes = []
    for path in page.get_drawings():
        if path['type'] == 's' and path['color'] and np.allclose(path['color'], (0, 0, 0.6), atol=0.01) \
                and len(path['items']) == 512 and path['width'] > 0.45:
            x, y = np.array([axes(*item[1]) for item in path['items']]).T
            sizes.append((np.ptp(x)/2, abs(np.dot(x, np.roll(y, 1)) - np.dot(y, np.roll(x, 1)))/2))
    minor, area = np.array(sorted(sizes)).T
    return np.sqrt(area/area[-1]), minor, area


def table(pdf):
    five, six = pdf[4], pdf[5]
    rho = np.linspace(0, 1, 101)
    density = curve(five, (395, 60, 512, 169), panel(five, 401, 510, 174.3, (0, 1), (4, 12)), BLACK)(rho)*1e19
    ions = curve(five, (120, 262, 236, 375), panel(five, 125, 235, 379.8, (0, 1), (0, 8)), BLACK)(rho)*1e4
    electrons = curve(five, (258, 262, 372, 375), panel(five, 263, 372, 379.8, (0, 1), (0, 2.5)), BLACK)(rho)*1e5
    particles = curve(five, (398, 262, 512, 375), panel(five, 401, 510, 379.8, (0, 1), (0, 3)), BLACK)(rho)*1e20
    inner = curve(five, (420, 285, 475, 325), panel(five, 420, 475, 330.6, (0.2, 0.6), (0, 3)), BLACK)(rho)*1e18
    q = curve(six, (258, 60, 372, 169), panel(six, 263, 375, 174.3, (0, 0.8), (0.8, 2.2)), BLACK)(rho)
    # Fig. 3 ends at 0.8. The logarithm goes on with its slope, which gives 3.1 at rho = 0.96 for q_95 = 3
    q = np.where(rho > 0.79, q[79]*(q[79]/q[69])**((rho - 0.79)/0.1), q)
    at, minor, area = surfaces(six)
    scale = minor[-1]*np.sqrt(area/area[-1])/minor  # (kappa/kappa_edge)^(1/2)
    radius = minor[-1]*rho/np.interp(rho, at, scale)
    kappa = area[-1]*rho[1:]**2/(np.pi*radius[1:]**2)
    kappa = np.append(kappa[0], kappa)
    slope = np.gradient(rho, radius)
    print('# rho, dV/drho [m^3], <|grad rho|^2> [m^-2], minor radius [m], q, n_e [m^-3], heating of electrons and ions, '
          'radiation [W/m^3], particles [m^-3 s^-1]')
    for row in list(zip(rho, 4*np.pi*MAJOR*area[-1]*rho, slope**2*(1 + kappa**-2)/2, radius, q, density, electrons, ions,
                   0*rho, np.where(rho < 0.6, inner, particles)))[1:]:
        print(' '.join(f'{x:.5g}' for x in row))


# Fig. 7, an image: T_i [keV], T_e [keV], n_e [1e19 m^-3], reading error 0.1
RHO = (0.1, 0.2, 0.3, 0.4, 0.5)
RESULTS = {'GENE electrostatic': ((17.7, 16.0, 14.0, 12.2, 10.5), (26.3, 23.0, 19.7, 16.3, 12.8), (14.0, 13.4, 13.0, 12.3, 11.2)),
           'GENE electromagnetic': ((19.6, 17.5, 15.0, 12.9, 10.8), (26.6, 24.0, 20.1, 16.4, 13.0), (12.8, 12.6, 12.2, 11.7, 11.1)),
           'QuaLiKiz': ((20.8, 17.4, 14.7, 12.6, 10.9), (26.5, 22.8, 18.9, 15.1, 12.4), (11.3, 11.3, 11.2, 10.9, 10.7))}


def compare(names):
    """Outputs of profile_transport beside Fig. 7"""
    print(f'{"":36}' + ''.join(f'{r:7}' for r in RHO))
    rows = dict(RESULTS)
    for name in names:
        block = open(name).read().split('\n\n')[0].splitlines()[1:]
        data = np.array([[float(x) for x in line.split()[:4]] for line in block]).T
        rows[name] = [np.interp(RHO, data[0], data[k])/unit for k, unit in ((2, 1e3), (1, 1e3), (3, 1e19))]
    for k, quantity in enumerate(('T_i [keV]', 'T_e [keV]', 'n_e [1e19/m^3]')):
        for name, values in rows.items():
            print(f'{quantity:15} {name:20}' + ''.join(f'{v:7.1f}' for v in values[k]))


if __name__ == '__main__':
    if sys.argv[1] == 'compare':
        compare(sys.argv[2:])
    else:
        table(pymupdf.open(sys.argv[1]))
