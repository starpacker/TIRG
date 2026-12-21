"""Pilot for forward transport of the six-zero powers."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'six'))
import kernel as a
import numpy as np
from math import factorial as fac
from collections import Counter,defaultdict
def data6():
    data=defaultdict(Counter)
    for t,w in a.weights().items():
        for j in range(max(t)):
            P=a.cut(t,j,w)
            a.merge(data[j,tuple(-1 if r>j else r for r in t)],P)
    return data
def test():
    z,v=np.polynomial.legendre.leggauss(32)
    z=(z+1)/2;v=v/2
    n=np.arange(0,7,2)
    m=2.974;h=.004
    q=np.array(a.rates)*.001
    stat=0
    D=defaultdict(lambda:np.zeros((len(z),4)))
    for (j,tau),P in data6().items():
        r=np.array(tau)
        for l in range(j+1):
            T=tuple(-1 if e<0 or e>l else int(e)for e in tau)
            f=z if j==l else 0*z
            x=f[:,None]+(1-f[:,None])*z[None,:]
            k=sum(float(c)*np.exp((t+b*x)/a.D) for (t,b,_),c in P.items())
            lag=j+x
            att=sum(q[i]*(lag if s<0 else s) for i,s in enumerate(r) if s<0 or s>l)
            u=((l+z)*(q[[s<0 for s in T]].sum()))[:,None]
            y=n[None,None,:]*m*(lag[:,:,None]-(l+z)[:,None,None])
            avg=((k*v)* (1-f[:,None]))[:,:,None]*np.exp(-h*(att[:,:,None]-u[:,:,None]+y))
            D[l,T]+=h*avg.sum(axis=1)
            if l==0:
                x=z
                lag=j+x
                att=sum(q[i]*(lag if s<0 else s)for i,s in enumerate(r))
                k=sum(float(c)*np.exp((t+b*x)/a.D) for (t,b,_),c in P.items())
                stat+=np.sum((v*k)[:,None]*np.exp(-h*(att[:,None]+n*m*lag[:,None])),axis=0)
    print('stat',stat*1e6)
    c=np.array([15/m**3,45/m**2,15/m,1.])
    s=np.sqrt([fac(i)/m**i for i in n])
    r=np.sqrt(2/np.prod(q)/24.)
    print('rms stat',r*np.linalg.norm(stat*c*s)*1e6)
    totals=Counter()
    for (l,T),x in D.items():
        y=v@abs(x)*1e6
        totals[T.count(-1)]+=y[-1]
        print(l,T,' '.join('%.4f'%u for u in y))
    print(totals,'total',sum(totals.values()))
if __name__=='__main__':test()
