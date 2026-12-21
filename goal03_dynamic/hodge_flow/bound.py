"""Weighted Bochner identity and joint polynomial correction for the true current."""
from itertools import combinations_with_replacement,combinations
from math import ceil,prod,factorial
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'hodge'))
import flow as h
from flow import ball,idof,group,rep,q,K,sums,DEN,fmt,unit,root,shell,size
assert __debug__
I=range(123)
beta=F('.824')
Z,T=h.budgets()
Z[2]=F('.247')**2

def mat(o,k):
    j=sums[k][122-o]
    return F() if j is None else (K[j]-K[o])/(25*(q[j]+q[o]+q[k]))
M=[[mat(o,k) for k in I] for o in I]
b=[sum(M[o][k]**2 for o in I) for k in I]
c=[sum(M[o][k]**2*(q[o]+q[k]/2) for o in I) for k in I]
d=[sum((M[o][k]*(q[o]+q[k]+q[j]))**2 for o in I if (j:=sums[k][122-o]) is not None) for k in I]
assert b[61]==d[61]==0

@lru_cache(None)
def entry(i,j):
    return sum(M[o][i]*M[122-o][j] for o in I)
@lru_cache(None)
def L(i,j):
    return entry(*rep((i,j)))

def table():
    a=sum(b[i]/q[i] for i in I)
    p=(beta**2+sum(1/r for r in q))/2-F('1.974')
    row=[sum(L(i,j)/q[j] for j in I) for i in I]
    assert all(L(i,122-i)==b[i] for i in I)
    const=a*p+sum(row[i]/q[i] for i in I)
    urows,w,g=h.make()
    assert all(w[i]==c[i] for i in I)
    us={tuple(t):(lo,hi) for t,n,lo,hi in urows}
    out=[[],[]]
    def add(t,x):
        o=len({tuple(sorted(A[i] for i in t)) for A in group})
        scale=F(DEN*o*factorial(len(t)),10**6*prod(factorial(r) for r in Counter(t).values()))
        z=x*scale
        out[0].append([list(t),o,z//1,ceil(z)])
        if len(t)==2:
            i=t[0]
            z-=scale*(c[i]+q[i]*b[i]/2)
        lo,hi=us.pop(t,(0,0))
        out[1].append([list(t),o,z//1+lo,ceil(z)+hi])
    del us[()]
    add((61,),beta*a)
    for i in I:
        t=(i,122-i)
        if t==rep(t):
            add(t,p*b[i]+a/2+2*row[i])
    for i,j in combinations_with_replacement(I,2):
        l=sums[i][j]
        if l is None:continue
        k=122-l
        t=(i,j,k)
        if t==rep(t):
            add(t,sum((beta-F(K[f],50))*L(g,r) for f,g,r in [(i,j,k),(j,k,i),(k,i,j)])/3)
    for i,j,k in combinations_with_replacement(I,3):
        l=idof.get(tuple(-a-b-c for a,b,c in zip(ball[i],ball[j],ball[k])))
        if l is None or l<k:continue
        t=i,j,k,l
        if t==rep(t):
            add(t,sum(L(u,v) for u,v in combinations(t,2))/12)
    assert not us
    return const,out

def price(rows,const):
    first,by=h.charge(rows)
    # Remaining n=3 Wick terms with j=2,3 displacement entries.
    D=h.cross.sums()
    xx=[]
    yy=[]
    for eps in map(F,['.03','.1','.3','1','3','9']):
        def R(p):return T[p]+eps*Z[p]
        blocks=Counter()
        for (j,m,g,w,k,p),val in D.items():
            if j==2 and m==1:
                blocks[w,k,p]+=ceil(val*h.cross.weight(j,g,eps))
        v=Counter()
        for (w,k,p),val in blocks.items():
            v[w,k]+=size(p)*val**2
        n=sum(min(v[0,x],v[0,1-y],v[1,1-x-y]) for x,y in [(0,0),(1,0),(0,1)])
        xx.append((root(F(n,unit**2)*R(4)*R(2)**2,4),eps))
        fixed=Counter()
        for word,o,l,r in rows:
            if len(word)!=3:continue
            mult=prod(factorial(x) for x in Counter(word).values())
            base=F(mult*max(l*l,r*r),DEN**2*o*6*3)
            for u,i in enumerate(word):
                p=shell((i,))
                a=K[i]+eps
                b=sum(K[k] for j,k in enumerate(word) if j!=u)/F(2)+eps
                fixed[p]+=ceil(unit*base/(size(p)*a*b))
        yy.append((root(F(max(fixed.values()),unit)*R(2)*R(4)),eps))
    for key,v in [('n3j2',xx),('n3j3',yy)]:
        y,e=min(v)
        by[key]=[fmt(y*10**6,-1),str(e)]
    other=sum(F(t[0]) for t in by.values())
    return dict(first=[fmt(first[0]),fmt(first[1],-1)],higher=by,
                upper=fmt(const+first[1]+other,-1),lower=fmt(const+first[0]-other))

def score(w):
    t=[1+k+F('4.313')/2 for k in K]
    return sum(w[i]/t[i] for i in I)-F('1.260486')*max(w[i]/t[i]**2 for i in I)/4

def gaussian_trace():
    # Wick pairings 12/34 and 14/23 are identical. Keep the crossing 13/24.
    square=sum(sum(M[o][k]**2/q[k] for k in I)**2 for o in I)
    crossed=F()
    for (o,),n in Counter(rep((j,)) for j in I).items():
        row=F()
        for i in I:
            a=sums[o][122-i]
            if a is None or not M[o][i]:continue
            for j in I:
                b=sums[a][122-j]
                e=sums[o][122-j]
                if b is None or e is None:continue
                row+=M[o][i]*M[a][j]*M[b][122-i]*M[e][122-j]/(q[i]*q[j])
        crossed+=n*row
    assert abs(crossed)<=square
    return 2*square+crossed

def main():
    const,rows=table()
    pe,comb=[price(r,const) for r in rows]
    cmin=score(c)
    c_delta=score([c[i]+q[i]*b[i]/2 for i in I])-sum(b)/2
    dgamma=[d[i]/q[i] for i in I]
    dmax=sum(dgamma)+2*root(T[2]*sum(z*z for z in dgamma))+T[2]*max(dgamma)
    alpha=1-F('.03058')*root(F(470))
    assert alpha>F('.0004')*470
    sym=dmax/4+F('.008')
    g4=gaussian_trace()
    w4=max(b)*max(b[i]/K[i] for i in I if K[i])*T[4]/2
    a2=(root(g4,4)+root(w4,4))**4
    corr=root(a2*sym)
    lower=c_delta-F(pe["upper"])-corr
    assert 0<lower<cmin
    return dict(c_lower=fmt(cmin),c_minus_delta_lower=fmt(c_delta),
                d_max=fmt(dmax,-1),sym_max=fmt(sym,-1),
                g4=fmt(g4,-1),w4=fmt(w4,-1),a2=fmt(a2,-1),corr=fmt(corr,-1),
                terms=len(rows[0]),gamma_Pe_upper=fmt(const,-1),P_e=pe,P_combined=comb,
                V_linear_lower=fmt(lower),V_lower=fmt(cmin**2/(2*cmin-lower)),
                v_minus_U_squared_upper=fmt(F(comb['upper'])+corr,-1))
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
