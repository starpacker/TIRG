"""Bernstein-weighted version of the moving p-norm. Import after the normal tighter and pweight modules."""
from types import SimpleNamespace
from math import comb,factorial
from functools import cache
from collections import Counter
import numpy as np
import pweight
from pweight import Move,subsets,z,f
@cache
def moments(cells,degree,lag,maxp=34):
    # E t^p for t=h(lag+(cell+U)/cells), U~Beta(j+1,d-j+1).
    j=np.arange(degree+1,dtype=float)
    origin=(lag+np.arange(cells)/cells)*f.h
    basis=[np.ones_like(j)]
    for p in range(maxp):basis.append(basis[-1]*(j+1+p)/(degree+2+p)*f.h/cells)
    table=[]
    for p in range(maxp+1):
        v=sum(comb(p,r)*origin[:,None]**(p-r)*basis[r]for r in range(p+1))
        table.append(v.reshape(-1))
    return np.asarray(table)
@cache
def moment(cells,degree,lag,p,c):
    v=moments(cells,degree,lag)
    assert p<=4 and lag>=0 and c>=0
    m=24
    top=(lag+1)*f.h
    coef=np.array([c**j/factorial(j)for j in range(m)])
    y=coef@v[p:p+m]
    # Exponential remainder; upper bound for all positive t in the interval.
    return y+v[p]*(top*c)**m*np.exp(top*c)/factorial(m)
class Beta(Move):
    def __init__(self,i,s,k,E,W,cells,degree):
        super().__init__(i,s,k,E,W)
        self.cells=cells;self.degree=degree;size=cells*(degree+1)
        self.N=SimpleNamespace(w=np.full(size,1./size))
        # Source coefficients without the time growth.
        self.t=np.zeros(size)
    def raw(self,p,theta):
        s=self.s
        prev={b:self.norm(p,b)for b in self.weighted}
        left=tuple(range(len(s)));past=()
        c=2*40.497/p
        t0=self.k
        first=True
        slots=sorted({b for a,b in s}|{0},reverse=True)
        offset=slots[0]
        for step in slots:
            lag=t0-step
            dt=lag*f.h
            k=z.total((self.i,)+tuple(s[j][0]for j in left))
            base=pweight.growth(k,p,theta)
            heat=.5*p*(1-theta)+theta
            @cache
            def recurrence(a,m,g):
                if first:
                    boot=moment(self.cells,self.degree,lag,m,g)*prev[a]**2
                    source=np.exp(c*f.h*offset)*np.sqrt(moment(self.cells,self.degree,lag,m+2,g+2*c))
                else:
                    assert m==0 and g==0.
                    boot=prev[a]**2
                    source=dt*np.exp(c*f.h*offset)*np.sqrt(moment(self.cells,self.degree,self.k-offset,0,2*c))
                if not a:return np.sqrt(boot)
                extra=0.
                for b,n in Counter(s[j][0]for j in a).items():
                    idx0=next(j for j in a if s[j][0]==b)
                    other=tuple(j for j in a if j!=idx0)
                    smaller=recurrence(other,m+1,g)if first else recurrence(other,0,0.)
                    boot+=heat*n*n*(1. if first else dt)*smaller**2
                    extra+=n*self.source(p,b,tuple(s[j][0]for j in other+past))
                return np.sqrt(boot)+source*extra
            vals={}
            for a in prev:
                om=base+theta*(1-2/p)*sum(f.q(s[j][0])for j in a)
                vals[a]=recurrence(a,0,2*om)if first else np.exp(om*dt)*recurrence(a,0,0.)
            first=False
            now=tuple(j for j in left if s[j][1]==step)
            past+=now
            left=tuple(j for j in left if s[j][1]<step)
            prev={a:vals[tuple(sorted(a+now))]for a in (tuple(left[j]for j in sub)for sub in subsets(len(left)))}
            t0=step
        return float(self.N.w@prev[()])
