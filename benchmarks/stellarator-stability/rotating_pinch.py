"""Growth rates of a screw pinch between two conducting cylinders in primitive variables.

Unknowns v, A (gauge without scalar potential) and p1 ~ exp(gamma t + i(m theta + k z)), Chebyshev
collocation in r on [ri, 1]. Bz = 1, Btheta = c r, p = c^2 (1 - r^2), density 1, mu0 = 1.
  gamma v  = -V.grad v - v.grad V - grad p1 + J1 x B + J x B1 - gyro - div Pi
  gamma A  = v x B + V x B1 - eta J1,  B1 = curl A
  gamma p1 = -V.grad p1 - v.grad p - gam p div v
V = (V0 + V1 r^2) e_z, gyro = (P w.grad v + w.grad(P v))/2, w = drift B x grad p/B^2, P across B. Pi is the parallel stress with par and
the isotropic one with nu. The plasma then sticks to the outer wall and slides on the inner one.
"""
import numpy as np, scipy.linalg as sl
def rates(m,k,c,eta,V0=0,V1=0,drift=0,par=0,nu=0,gam=5/3,ri=.3,N=40,near=0.1,num=1):
    j=np.arange(N+1); x=np.cos(np.pi*j/N); w=np.ones(N+1); w[0]=w[-1]=2; w*=(-1.)**j
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(w,1/w)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1))
    r=ri+(1-ri)*(x+1)/2; D=D*2/(1-ri); n=N+1; I=np.eye(n); O=0*I; d=np.diag; R=d(1/r)
    G=lambda a:[d(a[0]) if np.ndim(a[0]) else a[0]*I]
    im=1j*m; ik=1j*k
    curl=np.block([[O,-ik*I,im*R],[ik*I,O,-D],[-im*R,D+R,O]])
    div=np.hstack([D+R,im*R,ik*I]); grad=np.vstack([D,im*R,ik*I])
    def cross_l(a): # a x (.)
        a=[d(q*np.ones(n)) for q in a]
        return np.block([[O,-a[2],a[1]],[a[2],O,-a[0]],[-a[1],a[0],O]])
    B=[0*r,c*r,1+0*r]; J=[0*r,0*r,2*c+0*r]; dp=-2*c*c*r; p=c*c*(1-r*r)
    V=V0+V1*r*r; dV=2*V1*r
    th=np.block([[im*R,-R,O],[R,im*R,O],[O,O,im*R]]); zz=np.kron(np.eye(3),ik*I)
    def adv(wt,wz): return np.kron(np.eye(3),d(wt))@th+np.kron(np.eye(3),d(wz))@zz
    B2=B[1]**2+B[2]**2; b=[0*r,B[1]/np.sqrt(B2),B[2]/np.sqrt(B2)]
    P=np.block([[(I if i==l else O)-d(b[i]*b[l]) for l in range(3)] for i in range(3)])
    wt=drift*B[2]*dp/B2; wz=-drift*B[1]*dp/B2      # B x (dp e_r)
    W=adv(wt,wz); gyro=(P@W+W@P)/2
    bb=np.hstack([d(b[i]) for i in range(3)])
    s=bb@adv(b[1],b[2])-div/3
    tt,tz,zzS,rr=b[1]**2-1/3,b[1]*b[2],b[2]**2-1/3,-1/3
    Sd=np.vstack([D*rr+R@(rr*I-d(tt)), im*R@d(tt)+ik*d(tz), im*R@d(tz)+ik*d(zzS)])
    vis=3*par*Sd@s+nu*(2*grad@div-curl@curl)
    Vs=adv(0*r,V); sh=np.zeros((3*n,3*n)); sh[2*n:,:n]=d(dV)
    J1=curl@curl
    A=np.block([[-Vs-sh-gyro+vis, cross_l(J)@curl-cross_l(B)@J1, -grad],
                [-cross_l(B), cross_l([0*r,0*r,V])@curl-eta*J1, np.zeros((3*n,n))],
                [-np.hstack([d(dp),O,O])-gam*d(p)@div, np.zeros((n,3*n)), -ik*d(V)]])
    drop=[0,n-1]+([n,2*n] if nu else [])+[4*n,5*n-1]+[5*n,6*n-1]
    keep=np.setdiff1d(np.arange(7*n),drop)
    M=np.eye(7*n)
    if nu: # no tangential stress on the inner wall
        A[[2*n-1,3*n-1]]=0; M[[2*n-1,3*n-1]]=0
        A[2*n-1,n:2*n]=(D-R)[n-1]; A[3*n-1,2*n:3*n]=D[n-1]
    e=sl.eigvals(A[np.ix_(keep,keep)],M[np.ix_(keep,keep)]); e=e[np.isfinite(e)]
    return e[np.argsort(abs(e-near))][:num]
if __name__=='__main__':
    for N in (24,32,40):
        e=rates(1,-1/2.,.5+0j,1e-3,N=N,num=400); e=e[np.argsort(-e.real)]; print(N,e[:5])
