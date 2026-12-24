"""Ballooning near a magnetic island in a large-aspect-ratio tokamak with
circular surfaces: equation (26) of Hegna and Callen, Phys. Fluids B 4, 3031
(1992), on surfaces outside the island.

usage: python3 hegna_callen.py S ALPHA K2
prints the largest gamma^2 (q R/v_A)^2 without island, on the line through the
X phase and on the line through the O phase. K2 = (half width/distance at the O
phase)^2 is 1 on the separatrix.
"""
import sys

import numpy as np
from scipy.special import ellipk, ellipe, ellipj
from scipy.linalg import eigh_tridiagonal
def rate(s,a,k2,phase,qw=0.0,turns=6,n=6000,mod=1,th0=0.):
    """largest gamma^2 (qR/vA)^2 of eq. (26) on the line u* = phase + Omega theta"""
    th=np.linspace(-turns*np.pi,turns*np.pi,2*n+1)
    if k2==0: C=np.ones_like(th); C2=1.; CM=1.
    else:
        K=ellipk(k2);E=ellipe(k2)
        om=np.pi*qw/(2*np.sqrt(k2)*K)
        us=phase+om*th
        dn=ellipj(us*K/np.pi,k2)[2]
        C=np.pi/(2*K)/dn; C2=np.pi**2*E/(4*K**3*(1-k2))*1.; CM=np.pi/(2*K)/np.sqrt(1-k2)
    L=C2/C*s*(th-th0)-mod*a*CM*(np.sin(th)-np.sin(th0))
    P=C**2+L**2; D=a*CM*(C*np.cos(th)+L*np.sin(th))
    h=th[2]-th[0]
    b=P[1::2]; m=P[2:-1:2]; d=D[2:-1:2]
    diag=(d-(b[:-1]+b[1:])/h**2)/m; off=b[1:-1]/h**2/np.sqrt(m[:-1]*m[1:])
    return eigh_tridiagonal(diag,off,select='i',select_range=(len(diag)-1,len(diag)-1))[0][0]


if __name__ == "__main__":
    s, a, k2 = map(float, sys.argv[1:4])
    print("nested %.4f  X %.4f  O %.4f" % (rate(s, a, 0, 0), rate(s, a, k2, np.pi), rate(s, a, k2, 0)))
