"""Exact Schur witnesses for all 18 nontrivial scalar-kernel flattenings on the three camera shells."""
from pathlib import Path
import sys,json,ast
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import factorial as fac,comb,isqrt,prod,ceil
from importlib.util import module_from_spec,spec_from_file_location
base=Path(__file__).resolve().parent
spec=spec_from_file_location('hodge_exact',base.parent/'hodge_force'/'check.py')
h=module_from_spec(spec);spec.loader.exec_module(h)
def read(name):return json.loads((base.parent/'density_force_p'/name).read_bytes())
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return h.sub(a,b)
def neg(a):return sub(h.O,a)
def schur(k,table,cap):
    two=add(k,k)
    # Every column may meet only the two rows separated by 2k.
    d=defaultdict(F);o=defaultdict(F)
    for col in table.values():
        assert len(col)<=2
        for i,a in col:d[i]+=a
        if len(col)==2:
            (i,_),(j,_)=sorted(col)
            assert j==add(i,two) and i not in o
            o[i]=col[0][1]*col[1][1]
    return elimination(k,d,o,cap)
def elimination(k,d,o,cap):
    two=add(k,k)
    D=10**32;minD=D
    for i in sorted(d):
        p=(cap-d[i])*D
        a=p.numerator//p.denominator
        assert a>0
        if i in o:d[add(i,two)]+=o[i]*D/a
        minD=min(minD,a)
    return str(F(minD,D))
def exact23(k,degree,capD,capH):
    # Two real components indexed by +/- target. Unwhitened row Gram.
    diag=[defaultdict(F)for _ in range(2)]
    off=[defaultdict(F)for _ in range(2)]
    for i in h.K:
        for sign in (k,neg(k)):
            p=sub(sign,i)
            cols=[(p,)]if degree==2 and p in h.K else([]if degree==2 else h.pairs(p))
            j=add(i,add(k,k))
            cross=sign!=k and j in h.K
            for t in cols:
                q=4*prod(h.q[a]for a in t)
                def row(a,s):
                    T=(a,)+t
                    d=-F(1,6)if degree==3 else F(h.K[a]+h.K[t[0]]-h.K[s],100)-h.b/2
                    return d,h.kernel(s,T)
                v=row(i,sign)
                for b,r in enumerate(v):diag[b][i]+=r*r/q
                if cross:
                    for b,(r,y)in enumerate(zip(v,row(j,k))):off[b][i]+=r*y/q
    out=[]
    for u,cap in enumerate([capD,capH]):
        d={i:x/h.q[i]for i,x in diag[u].items()}
        o={i:v*v/(h.q[i]*h.q[add(i,add(k,k))])for i,v in off[u].items()}
        energy=2*fac(degree)*sum(d.values())
        out.append((energy,elimination(k,d,o,cap)))
    return out
def quartic(k,op):
    H={a:h.h(sub(k,a),k)for a in h.K}
    aux=defaultdict(lambda:[F(),F(),F()])
    for i,j in product(h.K,repeat=2):
        B=aux[add(i,j)]
        inv=1/(h.q[i]*h.q[j])
        c=H[i]+H[j]
        for n in range(3):B[n]+=inv*c**n
    X=defaultdict(F);Y=defaultdict(F)
    for i,j in product(h.K,repeat=2):
        p=add(i,j);a,b,c=aux[sub(k,p)]
        v=H[i]+H[j]
        x=(a*v*v+2*b*v+c)/(h.q[i]*h.q[j]*24**2)
        X[i]+=x;Y[p]+=x
    assert sum(X.values())==sum(Y.values())
    rec={}
    for r,w in enumerate((X,Y),1):
        cols=defaultdict(list)
        for a,x in w.items():
            cols[sub(k,a)].append((a,x/4))
            cols[sub(a,k)].append((neg(a),x/4))
        rec[r]=schur(k,cols,op[4,r])
    return 24*sum(X.values()),rec
def audit_moments(energy,op,ref):
    # Upward integer matrix followed by exact positive integer powers.
    facN=10**30
    def root(x):
        y=x*facN**2
        a=isqrt(ceil(y))
        return a+int(a*a<y)
    limit=max(map(int,ref))//2
    nmax=limit*(len(energy)-1)
    def falling(i,b):return prod(range(i-b+1,i+1))if i>=b else 0
    P=defaultdict(int)
    for d in range(1,len(energy)):
        s=[]
        for n in range(nmax+1):
            x=energy[d]/2+(s[n-d]if n>=d else F())
            for a in range(1,d):
                cap=op[d,min(a,d-a)]
                x+=comb(d,a)**2*fac(a)*falling(n,d-a)*cap
                m=n+d-2*a
                if n>=a and m<=nmax:P[m,n]+=comb(d,a)*root(falling(n,a)*falling(m,d-a)*cap)
            s.append(x)
            if n+d<=nmax:
                P[n,n+d]+=root(x);P[n+d,n]+=root(x)
    v=[1]+[0]*nmax
    for r in range(1,limit+1):
        y=[0]*(nmax+1)
        for (m,n),w in P.items():y[m]+=w*v[n]
        v=y
        target=F(ref[str(2*r)])*F('1.00000001')*facN
        assert sum(a*a for a in y)*4**r<=comb(2*r,r)*target**(2*r)
def generate():
    D=read('creator.json');H=read('center.json')
    out={}
    for name,k in [('a',(0,0,1)),('c',(0,1,2)),('d',(0,1,1))]:
        shell=H[str(k)]
        opH={ast.literal_eval(t):F(a)*F('1.000000001')for t,a in shell['flat'].items()}
        opD={(d,1):F(D[name]['flatten'][d])*F('1.000000001')for d in (2,3)}
        valsD=[F(),h.e1**2/h.q[k]]
        valsH=[F(),h.linear(k)**2/h.q[k]]
        rec={}
        for d in [2,3]:
            (a,x),(b,y)=exact23(k,d,opD[d,1],opH[d,1])
            valsD.append(a);valsH.append(b)
            rec['D'+str(d)]=x;rec['g'+str(d)]=y
        a,v=quartic(k,opH)
        valsH.append(a)
        rec.update({'g4_'+str(t):w for t,w in v.items()})
        audit_moments(valsD,opD,D[name]['higher'])
        audit_moments(valsH,opH,shell['moments'])
        out[name]=rec
    return dict(multiplier='1.00000001',min_pivots=out)
if __name__=='__main__':
    table=generate()
    p=base/'spectra.json'
    if '--store'in sys.argv:
        with p.open('x')as fp:json.dump(table,fp,indent=1);fp.write('\n')
    else:assert json.loads(p.read_bytes())==table
    print('Certified drift and center multiplicative cap',table['multiplier'])
