"""TERPSICHORE input deck for a fixed-boundary mode family.

The layout follows the QAS3 benchmark deck of TERPSICHORE (Apache-2.0,
https://gitlab.epfl.ch/spc/public/terpsichore, tag 1.2). IVAC = 0 selects the
fixed boundary, MODELK = 0 ideal MHD with the reduced kinetic energy (no
energetic particles), NSTA = nfp a
stability period of the whole torus. The stability table holds, for every
toroidal number n of the family (n = +-n0 mod nfp, |n| <= nmax over the full
torus), the poloidal numbers 0..mmax.

usage: python3 terpsichore_deck.py NFP N0 NMAX MMAX NJ NK AL0 [ROWS] > deck
ROWS = "n:mlo:mhi,..." replaces the family table by these rows (n over the
full torus in TERPSICHORE's phase m theta - n phi).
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
    out = []
    out.append("               LHD_n%d\nC\n" % n0)
    out.append("C        MM  NMIN  NMAX   MMS NSMIN NSMAX NPROCS INSOL\n")
    # Boozer table m <= bm, |n| <= bn periods; it must hold at least as many
    # modes as the Nyquist spectrum of the wout file.
    bm = int(os.environ.get("TPR_BOOZER_M", "24"))
    bn = int(os.environ.get("TPR_BOOZER_N", "5"))
    out.append("     %6d%6d%6d%6d%6d%6d%6d%6d\n" % (bm, -bn, bn, mmax, -nmax, nmax,
                                                1, 0))
    out.append("C\nC        NJ    NK  IVAC  LSSL  LSSD MMAXDF NMAXDF\n")
    out.append("     %6d%6d%6d%6d%6d%7d%7d\n" % (nj, nk, 0, 20000, 20000, 120, 40))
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
  1.6001e+00  0.0000e-00  0.6500e-00  0.0000e-00  1.0000e-00  1.6001e+00     +1

C    AWALL       EWALL       DWALL       GWALL       DRWAL       DZWAL   NPWALL
  6.5000e+00  1.5000e+00 -1.5000e-00  5.5000e-00  0.0000e-00 -0.0000e-00      0
C
C    RPLMIN       XPLO      DELTAJP      WCT        CURFAC
  1.0000e-05  1.0000e-06  4.0000e-02  6.6667e-01  1.0000e-00
C
C                                                             MODELK =      0
C
C     NUMBER OF EQUILIBRIUM FIELD PERIODS PER STABILITY PERIOD: NSTA = %6d
C
C     TABLE OF FOURIER COEFFIENTS FOR STABILITY DISPLACEMENTS
C
C M=  0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5 6 7 8 9 0 1 2 3 4 5  N
""" % nfp)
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
