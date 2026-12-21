"""Independent exact cone positivity test, directly in Y and nonzero energy V."""
from collections import Counter
from fractions import Fraction as F
from math import comb, lcm
from pathlib import Path
import json,sys

folder=Path(__file__).resolve().parent
assert __debug__
sys.path.insert(0,str(folder.parent/'six_defect'))
import static_mom as w
def load(p):
    return json.loads((folder/p).read_bytes(),parse_float=F)

class P(dict):
    def __init__(self,t):
        if isinstance(t,dict):super().__init__({k:v for k,v in t.items() if v})
        else:super().__init__({(0,0):F(t)} if t else {})
    def __add__(self,t):
        c=Counter(self)
        c.update(P(t))
        return P(c)
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,t):return self+(-P(t))
    def __rsub__(self,t):return P(t)+(-self)
    def __mul__(self,t):
        c=Counter()
        for (i,j),u in self.items():
            for (k,l),v in P(t).items():
                c[i+k,j+l]+=u*v
        return P(c)
    __rmul__=__mul__
    def __truediv__(self,t):return self*(1/F(t))
    def __pow__(self,n):
        if n==0:return P(1)
        if n==1:return self
        t=self**(n//2)
        return t*t*(self if n%2 else 1)
    def diff(self,i):
        return P({(a-(i==0),b-(i==1)):v*(a if i==0 else b)
                  for (a,b),v in self.items() if (a if i==0 else b)})


y=P({(1,0):1})
v=P({(0,1):1})
z=y+F('.824')
U=y*y+F('.115')*v
# Use the differential operator in variables (y,v), before completing the square.
def linear(f,k):
    return (f.diff(0).diff(0)+4*v*f.diff(1).diff(1)+244*f.diff(1)
            +(-z-z**3/6-z*v/2+F('.02')*k*v)*f.diff(0)
            +2*v*(-1-k-z*z/2-v/6)*f.diff(1))

def upper(j,d,s,k,weak):
    a=y-s
    H=a*a+d*v
    F0=H**j
    sq=(2*a+(6*z-F('.12')*k)*d)**2
    if weak:sq+=F('.12')**2*d*d*k*(81-k)
    return linear(F0,k)+j*v*H**(j-1)*sq/(48*d)


def convert(p,sign,axis):
    # y=sign*s, .115 v=s^2*t or y=sign*s*t, .115 v=s^2.
    # s>=0, t in [0,1]. Strip the common smallest radial power.
    c={(i+2*j,(i,j)[axis]):x*sign**i/F('.115')**j*3**(i+2*j) for (i,j),x in p.items()}
    m,n=map(max,zip(*c))
    a,b=map(min,zip(*c))
    den=lcm(*(v.denominator for v in c.values()))
    return [[sum(comb(n-r,j-r)*int(c.get((i,r),0)*den) for r in range(j+1))
             for j in range(n+1)] for i in range(a,m+1)]

def split(M):
    # Univariate Descartes bisection in positive coordinates.
    n=len(M)-1
    A=[]
    B=[]
    for i in range(n+1):
        A.append([sum(comb(n-k,i-k)*M[k][j] for k in range(i+1))<<(n-i) for j in range(len(M[0]))])
        B.append([sum(comb(k,i)*M[k][j] for k in range(i,n+1))<<i for j in range(len(M[0]))])
    return A,B


def certify(M,d=0):
    if all(min(row)>=0 for row in M):return 1,d
    if d>52 or min(M[0][0],M[-1][0],M[0][-1],M[-1][-1])<0:
        raise AssertionError((d,min(M[0][0],M[-1][0],M[0][-1],M[-1][-1])))
    x,z=split(M)
    a,b=certify(list(zip(*x)),d+1)
    c,e=certify(list(zip(*z)),d+1)
    return a+c,max(b,e)


def prove(p,terms,costs,weak):
    if weak:W=sum(x*U**i for i,x in enumerate(costs))-U**p
    else:W=sum(a*y**(2*i)*(F('.115')*v)**j for i,j,a,z in costs)-U**p
    stats={}
    for k in (9,81):
        G=W-sum(c*upper(j,d,s,k,weak) for j,d,s,c in terms)
        stats[str(k)]=[certify(convert(G,sgn,ax)) for sgn in (-1,1) for ax in (0,1)]
    return stats


def run():
    from longitudinal import run as improve
    long=improve()
    baseline=load('../tail/lyapunov.json')
    memo=load('../six_defect/static.json')['U']
    a=[F(x) for x in ('1','1.06','2.056','7.81','58.343')]
    assert all(F(x)<=b for x,b in zip(memo,a))
    orig={}
    for p,row in baseline.items():
        costs=[0,0,0,row['cubic'],row['quartic']]
        coef=F(row['multiplier'])
        assert coef>0 and F(row['upper'])==sum(x*y for x,y in zip(costs,a))
        orig[p]=prove(int(p),[(int(p)-1,F(row['delta']),0,coef)],costs,True)
    better={}
    for p,row in load('prices.json').items():
        c=row['costs']
        terms=row['terms']
        assert min(min(d,f) for j,d,s,f in terms)>0
        for i,j,b,z in c:
            exact=w.delta**j*sum(w.price(2*i-u,2*j-v,0,u,v,0)*comb(2*i,u)*comb(2*j,v)
                                 for u in range(2*i+1) for v in range(2*j+1))
            assert b>=0 and exact<=z
        k=sum(x*z for i,j,x,z in c)
        def reduced(i,j,z):
            if j or 2*i not in long:return z
            return min(z,F(long[2*i]['upper']))
        kk=sum(x*reduced(i,j,z) for i,j,x,z in c)
        assert kk<k<F(baseline[p]['upper'])
        better[p]=dict(upper=str(k),dual_upper=str(kk),witness=prove(int(p),terms,c,False))
    return dict(baseline=orig,new=better,longitudinal=long)


if __name__=='__main__':
    print(json.dumps(run(),indent=1))
