"""Moving p-weight bound. Use the same tighter module as the original direct estimate."""
from collections import Counter
from math import prod,sqrt,gamma
from functools import cache
import numpy as np
from tighter import drift,circular,subsets,z,f
@cache
def growth(k,p,theta):
    L=9*sum(map(abs,k))+2.974*max(map(abs,k))
    c=2./p+theta*2.*(p-2.)/p**2
    return max(0.,min(2*b/p-(c-2*e/p)*L for b,e in [(40.497,.68261479),(43.27802432937124,.632310375)]))
@cache
def holders(p,j):
    a=[]
    for r in (8,12,16,24,32,48,64):
        for l in ([1]if not j else [24,40,64,96]):
            v=1/p-1/r-j/l
            if v>.07:a.append((r,l,1/v))
    return a
class Move:
    def __init__(self,i,s,k,E,weighted):
        self.i,self.s,self.k=i,s,k
        self.E=E
        self.N=f.Nodes(10)
        self.t=f.h*(k+self.N.u)
        self.weighted=weighted
        self.values={}
        assert np.allclose(E,weighted[()],rtol=2e-9,atol=1e-22)
    def norm(self,p,slots=()):
        t=(p,slots)
        if t not in self.values:self.values[t]=circular(self.weighted[slots],p)
        return self.values[t]
    def source(self,p,b,other):
        candidates=[]
        for r,l,v in holders(p,len(other)):
            c=drift(b,r)
            if len(other):c*=prod(gamma(1.+.5*l)**(1./l)/sqrt(f.q(t))for t in other)
            candidates.append(c*self.norm(v)*np.exp(2*40.497*self.t/p))
        return np.min(candidates,axis=0)
    def raw(self,p,theta):
        assert p>=2 and 0<=theta<=1
        s=self.s
        prev={b:self.norm(p,b)for b in self.weighted}
        left=tuple(range(len(s)));past=()
        t0=self.t
        for step in sorted({b for a,b in s}|{0},reverse=True):
            dt=t0-step*f.h
            k=z.total((self.i,)+tuple(s[j][0]for j in left))
            base=growth(k,p,theta)
            R={};charged={}
            for a in sorted(prev,key=len):
                om=base+theta*(1.-2./p)*sum(f.q(s[j][0])for j in a)
                R0=prev[a]
                if a:
                    heat=0.;flux=0.
                    for b,n in Counter(s[j][0]for j in a).items():
                        o=next(j for j in a if b==s[j][0])
                        smaller=tuple(j for j in a if j!=o)
                        heat+=n*n*R[smaller]**2
                        extra=tuple(s[j][0]for j in smaller+past)
                        flux+=n*self.source(p,b,extra)
                    R0=np.sqrt(R0*R0+(.5*p*(1-theta)+theta)*dt*heat)+dt*flux
                R[a]=R0
                charged[a]=np.exp(om*dt)*R0
            now=tuple(j for j in left if s[j][1]==step)
            past+=now
            left=tuple(j for j in left if s[j][1]<step)
            prev={a:charged[tuple(sorted(a+now))]for a in (tuple(left[j]for j in sub)for sub in subsets(len(left)))}
            t0=step*f.h
        assert not left
        return float(self.N.w@prev[()])
    def __call__(self,p):
        return min(self.raw(p,t)for t in ((0.,1.)if p>2 else(0.,)))
def move(i,s,k,E,weighted,p):
    return Move(i,s,k,E,weighted)(p)
def reprice(account):
    field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,account.i))))]
    choices={r:account(1./(.5-1./r))for r in range(4,25,2)}
    return np.array([account(2.),choices[4],min(x*float(field[str(t)])for t,x in choices.items()),float(field['2'])])
