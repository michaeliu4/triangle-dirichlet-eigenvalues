"""Numerical illustration of the Airy gap ratio in Figure 2. No proof uses these values."""
from scipy.optimize import brentq
from scipy.special import airy
import numpy as np

def levels(b,step):
    a=1-b
    def mismatch(u):
        p,q=airy(-a**(2/3)*u)[:2]
        r,s=airy(-b**(2/3)*u)[:2]
        return b**(1/3)*q*r+a**(1/3)*s*p
    x=np.arange(0,10+step,step)
    v=mismatch(x)
    roots=[brentq(mismatch,x[j],x[j+1],xtol=1.e-14) for j in np.flatnonzero(v[:-1]*v[1:]<0)[:4]]
    assert len(roots)==4
    return np.array(roots)

def ratio(b):
    u=levels(b,.05)
    assert np.max(abs(u-levels(b,.01)))<1.e-11
    return (u[3]-u[1])/(u[2]-u[1])

if __name__=="__main__":
    for b in np.linspace(0,0.5,41):
        print(f"({b:.4f},{ratio(b):.7f})")
    for x,y in [(0,.30),(.30,.5)]:
        print("intersection with 1.86:",brentq(lambda b:ratio(b)-1.86,x,y))

