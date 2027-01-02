"""Current driven by the Bernstein wave: MILCA against GENRAY on the equilibrium of bernstein_genray.py (README.md).

Usage: current_bernstein.py EC_HEATING GENRAY_DIRECTORY XGENRAY WORK_DIRECTORY
"""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bernstein_genray as wave
import current_iter as drive


def main():
    program, source, other = (os.path.abspath(p) for p in sys.argv[1:4])
    os.makedirs(sys.argv[4], exist_ok=True)
    os.chdir(sys.argv[4])
    wave.equilibrium('solovev.geqdsk')
    adjoint = drive.ADJOINT.replace('n_harm_adj_min=1, n_harm_adj_max=1', 'n_harm_adj_min=0, n_harm_adj_max=2')
    for toroidal, poloidal in ((-33, 8), (-30, 5), (-35, 10)):
        m = wave.milca(program, toroidal, poloidal, charge=1)
        print('%d, %d: MILCA %.2f kA per absorbed MW, rho %.4f, N_par %.4f' % (
            toroidal, poloidal, m['current'], m['rho'], m['par']), flush=True)
        for name, kind, extra in (('Cohen', 3, ''), ('Lin-Liu', 4, ''), ('adjoint', 6, adjoint)):
            g = wave.genray(source, other, toroidal, poloidal, 6, drive=kind, adjoint=extra)
            hot = np.where(g['wnper'] > 5)[0]
            c = wave.centre(g, hot, g['delpwr'][hot])
            x = math.log(math.sqrt(wave.density(c[2])/1e6)/wave.temperature(c[2]))
            value = g['current']/(g['delpwr'][hot[0]] - g['delpwr'][hot[-1]])
            print('   GENRAY %-8s %8.2f, Coulomb logarithm of MILCA %8.2f, rho %.4f, N_par %.4f, at the conversion %.2f' % (
                name, value, value*(24 - x)/(31.3 - math.log(1e3) - x), c[2], c[3],
                g['outside']/g['delpwr'][0]), flush=True)


if __name__ == '__main__':
    main()
