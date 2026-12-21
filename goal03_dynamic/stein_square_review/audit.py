"""Independent orbit and spectral check of matrix-square and signed moment bounds."""
from pathlib import Path
import sys,json
from math import prod,ceil
from collections import Counter
from fractions import Fraction as F
from functools import cache
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.stein_noise_review.verify import (
    S, K, q, e1, o, m, pairs, prices, neg, add, root, gaussian,
    trunc, lin, quad, scale)
assert __debug__
def printed(x):
    z=ceil(x*10**16)
    return str(z//10**16)+'.'+str(z%10**16).zfill(16)
def orbit(t):
    return tuple(sorted(map(abs,t)))
orbits=Counter(map(orbit,S))
def sub(a,b):
    return add(a,neg(b))


def rawblocks():
    # Fix h after keeping one labelled quadratic input, and set i=a-h, j=h-b.
    # Only one h per signed-permutation orbit. Pure Python integer scalar products.
    mass=Counter()
    u1=u2=0
    count=0
    weights=Counter(map(orbit,pairs))
    for h,mult in weights.items():
        labels=[a for a in S if sub(a,h) in qset]
        assert len(labels)==len(pairs[h])
        row=[]
        kb=K(h)
        for a in labels:
            i=sub(a,h)
            zz=[]
            for b in labels:
                j=sub(h,b)
                u=K(add(b,i))
                val=quad(K(a),K(b),K(i),K(j),u,kb,a==b)
                assert val==quad(K(a),K(b),K(j),K(i),kb,u,a==b)
                zz.append(val)
            mass[orbit(a)]+=mult*sum(v*v for v in zz)
            count+=mult*len(zz)
            row.append(zz)
        assert row==list(map(list,zip(*row)))
        if h in qset:
            v=[trunc(lin(K(b),kb,K(sub(b,h))),q(sub(b,h))) for b in labels]
            u1+=mult*sum(sum(x*y for x,y in zip(r,v))**2 for r in row)
        # Compute tr(X_h^4) by symmetry of X_h.
        for i,r in enumerate(row):
            for j in range(i+1):
                u2+=mult*(1 if j==i else 2)*sum(x*y for x,y in zip(r,row[j]))**2
    assert count==599011 and all(mass[a]%orbits[a]==0 for a in orbits)
    return {a:mass[a]//orbits[a] for a in orbits},u1,u2,len(weights)


qset=set(S)
def linear_moments(a):
    # V_aa = E sum_b |L_ab|^2. No rounding in V itself.
    rank=0
    val=F()
    count=0
    for b in S:
        i=sub(a,b)
        if i not in qset:continue
        raw=lin(K(a),K(b),K(i))
        val+=raw**2/q(i)
        rank+=trunc(raw,q(i))**2
        count+=1
    return val,rank,count


def exact():
    v2,u1,u2,bins=rawblocks()
    V,D,rows={},{},{}
    count=0
    low=F(1)
    for a,w in orbits.items():
        p=prices(a)
        low=min(low,p[5])
        D[a]=p[1]+p[2]
        V[a],v1,n=linear_moments(a)
        count+=n*w
        rows[a]=(trunc(-e1/q(a))**2,v1,v2[a])
    assert count==7009 and max(D.values())<F('.034') and e1<0
    assert low>F('.539')**2
    u0=sum(orbits[a]*(x+y+2*z)**2 for a,(x,y,z) in rows.items())
    def n(m,j):
        return sum(orbits[a]*v[m]*v[j] for a,v in rows.items())
    def r(x):
        return root(F(x,scale**4),2)
    A=[r(u0),2*r(n(0,1))+4*r(u1),2*r(n(0,2))+r(n(1,1))+4*r(u2),
       2*r(n(1,2)),r(n(2,2))]
    s=max(V.values())
    t=sum(w*V[a]**2 for a,w in orbits.items())
    d=sum(w*D[a]**4 for a,w in orbits.items())
    return A,(s,t,d),dict(orbits=bins,u0=u0,u1=u1,u2=u2,
                     uncontracted={str(i)+str(j):n(i,j) for i,j in
                     [(0,1),(0,2),(1,1),(1,2),(2,2)]})


def square(A):
    slots=[123,7009,599011]
    delta=gaussian([root(F(r),2)/scale for r in slots],32)
    coeff=gaussian(A,16)
    table={}
    for j in range(1,9):
        ps=4*j
        full=root(coeff[2*j],ps)+root(delta[ps],ps)
        table[str(ps)]={'M_op':printed(full),'N_op':printed(full/F('1.539'))}
    return dict(coefficients=list(map(printed,A)),bounds=table)


def split(sta,op,hs):
    s,t,d=sta
    gn={2:3*t}
    for k in range(3,29):
        gn[k]=gn[k-1]*(2*k-1)*s
    den=F('1.539')
    tab={}
    for p in range(2,29,2):
        u=hs[str(p)]
        neg=(F('.034')+root(gn[max(2,p//2)],max(4,p)))/den
        c=root(123**(p//2-1)*gn[p],2*p)
        rem=(c+root(d,4))**2/(2*den**2)
        full=min(F(u['N']),rem+F(u['M'])/2)
        if p==2:
            v=F(op['4']['M_op'])
        elif p%4:
            v=root(prod(F(op[str(i)]['M_op'])**i for i in (p-2,p+2)),2*p)
        else:
            v=F(op[str(p)]['M_op'])
        pos=root(1+v,2)-1
        bound=min(root(pos**p+neg**p,p),v/den,full)
        tab[str(p)]={k:printed(x) for k,x in zip(
            ('HS','op','negative','positive','remainder_HS'),(full,bound,neg,pos,rem))}
    return dict(variance=printed(s),trace_V2=printed(t),trace_shift4=printed(d),bounds=tab)


def run():
    source=lambda name:json.loads((here.parent/'stein'/(name+'.json')).read_bytes())
    A,sta,raw=exact()
    check=square(A)
    assert check==source('square')
    sig=split(sta,check['bounds'],source('noise')['bounds'])
    assert sig==source('signed')
    return dict(blocks=raw,coefficients=check['coefficients'],matching_square=16,
                variance=sig['variance'],trace_V2=sig['trace_V2'],trace_shift4=sig['trace_shift4'],
                matching_signed=70)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
