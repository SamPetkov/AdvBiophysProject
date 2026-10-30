"""Optional Numba acceleration of the SAME implicit split step.

No altered equations or tolerances fitted to a result. Compared against the
SciPy/reference implementation in test_channels.py; no parallel reductions.
"""
import numpy as np
from numba import njit

@njit(cache=True)
def advance(B,C,F,s,copied,dt,dx,volume,supply,kon,koff,gain,half_load,
            diffusivity,basal,feedback,hopping,J,alpha):
    n=len(B);m=n-copied
    new_s=np.zeros(n);injected=0.;removed=0.
    if m:
        k=np.empty(m);diag=np.empty(m);rhs=np.empty(m);upper=np.empty(m)
        r=dt*diffusivity/(dx*dx)
        mean=0.
        for j in range(m):mean+=s[copied+j]
        mean/=m;mix=np.exp(-hopping*dt)
        for j in range(m):
            i=copied+j;k[j]=basal+feedback*B[i]/C[i]
            degree=2.
            if j==0 or j==m-1:degree=1.
            if m==1:degree=0.
            diag[j]=1.+dt*k[j]+degree*r;upper[j]=-r
            rhs[j]=mix*s[i]+(1.-mix)*mean
        rhs[0]+=dt*J/dx;injected=dt*J
        for j in range(1,m):
            w=-r/diag[j-1];diag[j]-=w*upper[j-1];rhs[j]-=w*rhs[j-1]
        new_s[-1]=rhs[-1]/diag[-1]
        for j in range(m-2,-1,-1):new_s[copied+j]=(rhs[j]-upper[j]*new_s[copied+j+1])/diag[j]
        for j in range(m):removed+=dt*dx*k[j]*new_s[copied+j]
    total=F+supply
    for i in range(n):total+=B[i]
    if total == 0.:
        return B.copy(),0.,new_s,injected,removed
    rate=np.empty(n);den0=np.empty(n);bfrac=np.empty(n)
    rcap=np.empty(n);rtotal=np.empty(n)
    for i in range(n):
        a=1.+gain*new_s[i]/(half_load+new_s[i])
        rate[i]=dt*kon*a**alpha/volume
        den0[i]=1.+dt*koff*a**(alpha-1.)
        bfrac[i]=B[i]/total;rcap[i]=rate[i]*C[i];rtotal[i]=rate[i]*total
    # Root in free-pool FRACTION, with a compensated positive sum.
    lo=0.;hi=1.;x=min((F+supply)/total,1.);converged=False
    for _ in range(100):
        bound=0.;correction=0.;hp=1.
        for i in range(n):
            den=den0[i]+rtotal[i]*x
            value=(bfrac[i]+rcap[i]*x)/den
            y=value-correction;tmp=bound+y;correction=(tmp-bound)-y;bound=tmp
            hp+=rate[i]*(C[i]*den0[i]-B[i])/(den*den)
        h=x+bound-1.
        if abs(h)<=8*np.finfo(np.float64).eps:
            converged=True;break
        if h>0:hi=x
        else:lo=x
        new=x-h/hp
        if new<=lo or new>=hi:new=.5*(lo+hi)
        x=new
    if not converged:
        raise RuntimeError('dimensionless fast binding root did not converge')
    new_B=np.empty(n)
    for i in range(n):new_B[i]=total*(bfrac[i]+rcap[i]*x)/(den0[i]+rtotal[i]*x)
    return new_B,total*x,new_s,injected,removed
