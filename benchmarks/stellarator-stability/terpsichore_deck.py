"""TERPSICHORE input deck for a mode family with a fixed or a free boundary.

The layout follows the QAS3 benchmark deck of TERPSICHORE (Apache-2.0,
https://gitlab.epfl.ch/spc/public/terpsichore, tag 1.2). IVAC = 0 selects the
fixed boundary, IVAC > 0 a vacuum of IVAC radial cells up to an ideal wall, the
plasma boundary with its harmonics m > 0 multiplied by AWALL (NOWALL = -1, and
WCT = -99 to switch off TERPSICHORE's shift of that wall),
NSTA = nfp a stability period of the whole torus. MODELK = 0 is ideal MHD with the
reduced kinetic energy, MODELK = 2 ideal MHD with |xi_perp|^2, which needs github.com/krystophny/terpsichore/pull/5. DELTAJP
smooths the parallel current at the rational surfaces. The value 4e-2 of the
QAS3 deck lowers the growth of a resonant interchange by about 30 %.

TERPSICHORE prints omega^2 mu0 rho/B^2 in 1/m^2. Multiplied by (R0^2/F)^2, F the
edge poloidal-current function in T m, it is Lambda of docs/stability-flux-coordinates.md (S3.6). The stability table holds, for every
toroidal number n of the family (n = +-n0 mod nfp, |n| <= nmax over the full
torus), the poloidal numbers 0..mmax.

usage: python3 terpsichore_deck.py NFP N0 NMAX MMAX NJ NK AL0 [ROWS] > deck
ROWS = "n:mlo:mhi,..." replaces the family table by these rows (n over the
full torus in TERPSICHORE's phase m theta - n phi).
environment: TPR_BOOZER_M, TPR_BOOZER_N (Boozer table, default 24 and 5
periods), TPR_MODELK (default 0), TPR_DELTAJP (default 1e-5),
TPR_IVAC (default 0), TPR_AWALL (default 2), WOUT (wout file whose Nyquist spectrum the table must hold).
"""
import os
import sys


def table_row(flags, n, width):
    return "     " + "".join("%2d" % f for f in flags[:width]) + "%3d\n" % n


def main():
    nfp, n0, nmax, mmax, nj, nk = (int(a) for a in sys.argv[1:7])
    al0 = float(sys.argv[7])
    rows = {}
    if len(sys.argv) > 8:
        for item in sys.argv[8].split(","):
            n, lo, hi = (int(v) for v in item.split(":"))
            rows[n] = (lo, hi)
        # TERPSICHORE takes m = 0 from the rows n > 0 only. (0, n) and (0, -n) are
        # the same real harmonic, so m = 0 of a row n < 0 moves to the row -n.
        for n in [n for n, (lo, hi) in rows.items() if n < 0 and lo == 0]:
            rows[n] = (1, rows[n][1])
            if -n not in rows:
                rows[-n] = (0, 0)
            elif rows[-n][0] > 1:
                sys.exit("m = 0 of the row %d needs the row %d to start at 0 or 1" % (n, -n))
            else:
                rows[-n] = (0, rows[-n][1])
    out = []
    out.append("               LHD_n%d\nC\n" % n0)
    out.append("C        MM  NMIN  NMAX   MMS NSMIN NSMAX NPROCS INSOL\n")
    # A table with fewer modes than the Nyquist spectrum of the wout file
    # makes TERPSICHORE 1.2 write outside its arrays.
    bm = int(os.environ.get("TPR_BOOZER_M", "24"))
    bn = int(os.environ.get("TPR_BOOZER_N", "5"))
    modelk = int(os.environ.get("TPR_MODELK", "0"))
    deltajp = float(os.environ.get("TPR_DELTAJP", "1e-5"))
    ivac = int(os.environ.get("TPR_IVAC", "0"))
    awall = float(os.environ.get("TPR_AWALL", "2"))
    # range of the vacuum label: a value above about awall - 1 makes the vacuum
    # surfaces intersect in front of the wall
    dsvac = float(os.environ.get("TPR_DSVAC", min(1.0, awall - 1)))
    if "WOUT" in os.environ:
        import netCDF4
        with netCDF4.Dataset(os.environ["WOUT"]) as d:
            need = len(d.dimensions["mn_mode_nyq"])
        have = (bm + 1) * (2 * bn + 1) - bn
        if have < need:
            sys.exit("Boozer table of %d modes, wout spectrum of %d: raise "
                     "TPR_BOOZER_M or TPR_BOOZER_N" % (have, need))
    out.append("     %6d%6d%6d%6d%6d%6d%6d%6d\n" % (bm, -bn, bn, mmax, -nmax, nmax,
                                                1, 0))
    out.append("C\nC        NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF\n")
    out.append("     %6d%6d%6d%6d%6d%7d%7d\n" % (nj, nk, ivac, 20000, 20000, 120, 40))
    out.append("C\nC     TABLE OF FOURIER COEFFIENTS FOR BOOZER COORDINATES\n")
    out.append("C     EQUILIBRIUM SETTINGS ARE COMPUTED FROM FIT/VMEC\nC\n")
    out.append("C M=  0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7"
               " 8 9 0 1 2 3 4 5 6  N\n")
    for n in range(-bn, bn + 1):
        flags = [1 if m <= bm else 0 for m in range(37)]
        if n < 0:
            flags[0] = 0
        out.append(table_row(flags, n, 37))
    out.append("""C
      LLAMPR      LVMTPR      LMETPR      LFOUPR
           0           0           0           0
      LLHSPR      LRHSPR      LEIGPR      LEFCPR
           0           0           1           1
      LXYZPR      LIOTPL      LDW2PL      LEFCPL
           0           0           0           1
      LCURRF      LMESHP      LMESHV      LITERS
           1           1           2           1
      LXYZPL      LEFPLS      LEQVPL      LPRESS
           0           0           0           0
C
C    PVAC        PARFAC      QONAX        QN         DSVAC       QVAC    NOWALL
  1.6001e+00  0.0000e-00  0.6500e-00  0.0000e-00  %10.4e  1.6001e+00     -1

C    AWALL       EWALL       DWALL       GWALL       DRWAL       DZWAL   NPWALL
  %10.4e  1.5000e+00 -1.5000e-00  5.5000e-00  0.0000e-00 -0.0000e-00      0
C
C    RPLMIN       XPLO      DELTAJP      WCT        CURFAC
  1.0000e-05  1.0000e-06  %10.4e -9.9000e+01  1.0000e-00
C
C                                                             MODELK = %6d
C
C     NUMBER OF EQUILIBRIUM FIELD PERIODS PER STABILITY PERIOD: NSTA = %6d
C
C     TABLE OF FOURIER COEFFIENTS FOR STABILITY DISPLACEMENTS
C
C M=  0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5  N
""" % (dsvac, awall, deltajp, modelk, nfp))
    for n in range(-nmax, nmax + 1):
        if rows:
            lo, hi = rows.get(n, (1, 0))
            flags = [1 if lo <= m <= hi else 0 for m in range(56)]
        else:
            member = n % nfp in (n0 % nfp, (-n0) % nfp)
            flags = [1 if member and m <= mmax else 0 for m in range(56)]
        if n <= 0:
            flags[0] = 0
        out.append(table_row(flags, n, 56))
    out.append("C\nC   NEV NITMAX         AL0      EPSPAM IGREEN MPINIT\n")
    out.append("%7d%7d%12.3E%12.3E%7d%7d\n" % (1, 1500, al0, 1e-4, 0, 0))
    sys.stdout.write("".join(out))


if __name__ == "__main__":
    main()
