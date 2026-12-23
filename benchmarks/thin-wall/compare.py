"""Decay times and loop response of MILCA (CASE-N.milca) against ThinCurr (CASE-N.tc)
for N = 16, 32 and 48 in the current directory."""
import numpy as np


def rd(f):
    l=open(f).read().split('\n'); return complex(*[float(v) for v in l[1].split()]),np.array([float(v) for v in l[2:] if v])
for c in 'plate cylinder torus port parts'.split():
    D={}
    for n in (16,32,48):
        fm,tm=rd(f'{c}-{n}.milca'); ft,tt=rd(f'{c}-{n}.tc'); D[n]=(fm,tm)
        print(c,n,len(tm),'max dt %.1e'%np.max(abs(tm/tt-1)),'flux %.1e'%(abs(fm-ft)/abs(ft)),'tau1 %.5e'%tm[0],'tau100 %.4e'%tm[99],'flux',fm)
    t16,t32,t48=(D[n][1] for n in (16,32,48)); lim=(9*t48-4*t32)/5; k=[0,1,4,9]
    print('  order', np.log((t16-lim)/(t32-lim))[k]/np.log(2),'err48',np.max(abs(t48/lim-1)[:100]), abs(t48/lim-1)[k])
