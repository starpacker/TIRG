"""Conditional variance cross-check with all Fourier legs, fully integer tail integration."""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
from math import ceil,isqrt
from itertools import product
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.stein_noise_review.verify import (
    S,o,add,K,q,m,ell,e1,lin,raw,prices)
from goal03_dynamic.stein_op import bound
assert __debug__
orb=lambda k:tuple(sorted(map(abs,k)))
sizes=Counter(map(orb,S))
reps=sorted(sizes)
count=[sizes[k] for k in reps]
assert len(reps)==10 and [(a,c) for a,c in sizes.items() if K(a)==81]==[((0,0,3),6),((1,2,2),24)]
idx={a:i for i,a in enumerate(reps)}
st=set(S)
M=len(reps)
bits=160
unit=1<<bits
rnd=lambda x:ceil(x*unit)
div=lambda x,y:-((-x)//y)
mul=lambda x,y:-((-x*y)>>bits)


def data():
    # Enumerate every oriented input and every Gaussian leg independently.
    blocks=defaultdict(lambda:[Counter() for _ in range(5)])
    full=Counter()
    vert=Counter()
    ax=Counter()
    col=Counter()
    origin=Counter()
    zero=Counter()
    coeff=Counter()
    for i,j in product(S,repeat=2):
        k=add(i,j)
        a,b,c=map(K,(k,i,j))
        # Direct coherent row and distinct auxiliary coordinates; summed over
        # Fourier output legs for the left variance, Gaussian legs for the right.
        g=raw(b,b,c,c,a)/q(j)
        v=m/3/((m+b)**2+(m+c)**2)/q(j)
        assert g>=0 and v>0
        col[i]+=g+v
        full[k]+=g
        ax[k]=max(ax[k],v)
        if k in st:
            l=lin(a,b,c)
            vert[k]+=l*l/q(j)
            if j==o:
                zero[i]=l
                origin[i]=g+v
                continue
        assert j!=o
        z=orb(i)
        row=blocks[k]
        row[3][z]+=g
        row[4][z]=max(row[4][z],v)
        coeff[i]+=v
        if k in st:
            # Given xi_0, both ordered quadratic insertions reduce to one input.
            t=raw(a,b,c,0,a)+raw(a,b,0,c,b)
            row[0][z]+=l*l/q(j)
            row[1][z]+=2*l*t/q(j)
            row[2][z]+=t*t/(m*q(j))
    assert max(vert.values())<F('.0065')
    assert max(col.values())<F('.034')
    assert max(full[k]+ax[k] for k in full)<F('.034')
    assert all(prices(i)[5]>F('.29') for i in reps)
    assert all(col[i]+e1/q(i)>0 for i in S)
    exact={i:(origin[i],zero[i],col[i]+e1/q(i),col[i]-origin[i],coeff[i],blocks[i])
           for i in S}
    assert all(exact[i]==exact[orb(i)] for i in S)
    ext=Counter()
    outer=defaultdict(Counter)
    for a,j in product(S,repeat=2):
        k=add(a,j)
        if k in st:continue
        g=raw(K(a),K(a),K(j),K(j),K(k))/q(j)
        v=m/3/(q(a)**2+q(j)**2)/q(j)
        outer[k][orb(a)]+=g+v
    for k,row in outer.items():
        assert outer[orb(k)]==row
        for a,num in row.items():ext[a]=max(ext[a],num)
    assert (len(outer),len(full))==(706,829)
    cmp,ref=bound.data()
    assert cmp=={k:exact[k] for k in reps} and ref==ext
    return exact,ext


def inverse_root():
    r=isqrt(int(unit**2/m))
    assert r*r<=unit**2/m<(r+1)**2
    return (F(r,unit),F(r+1,unit))


def precompute(exact,ext):
    # Delta_i(z) and sum a_ki(z)^2 over input orbits as integer enclosures.
    # z=t/16, -224<=t<=224. The grid includes zero.
    lower,higher=inverse_root()
    def table(x,y,z):
        # x + y*t/(16*sqrt(m)) + z*t*t/256
        p1,p2=sorted((y*lower/16,y*higher/16))
        return (rnd(x),rnd(p2),-rnd(-p1),rnd(z/256))
    def get(a,t):
        x,u,v,w=a
        return x+(u if t>=0 else v)*t+w*t*t
    pos=[];neg=[];legs=[];symmetric=[]
    left=[];right=[];mass=[];tail=[]
    for i in reps:
        a,l,d,b,c,r=exact[i]
        pos.append(table(-d,l,a))
        neg.append(table(d,-l,-a))
        legs.append([table(r[0][j],r[1][j],r[2][j]) for j in reps])
        left.append(rnd(b))
        right.append(([rnd(r[3][j]) for j in reps],[rnd(r[4][j]) for j in reps]))
        mass.append(rnd(c*sizes[i]))
        tail.append(rnd(max(m/3/(q(i)**2+q(j)**2)/q(j) for j in S if j!=o)))
    for t in range(-224,224):
        T=t+1
        assert t*T>=0
        p=[max(get(x,t),get(x,T)) for x in pos]
        d=[x+max((u if t>=0 else v)*t,(u if T>=0 else v)*T)+w*min(t*t,T*T)
           for x,u,v,w in neg]
        g=[[max(get(x,t),get(x,T)) for x in row] for row in legs]
        assert all(min(row)>=0 for row in g)
        z2=unit*min(t*t,T*T)//512
        density=div(399*expneg(z2),16000)
        symmetric.append((p,d,g,density))
    return symmetric,(left,right,mass,tail,[rnd(ext[i]) for i in reps])


def expneg(x):
    assert x>=0
    # The first reciprocal and all squares rounded toward positive infinity.
    w=div(unit*(unit<<18),(unit<<18)+x)
    for _ in range(18):
        if w==1:return w
        w=mul(w,w)
    return w


def evaluate(level,delta,z,positive,blocks):
    diff=[level-a for a in delta]
    if min(diff)*100000<unit:return unit
    rho=[div(unit*unit,a) for a in diff]
    def dot(row):
        return -((-sum(x*y for x,y in zip(row,rho)))>>bits)
    def largest(row):
        return -((-max(x*y for x,y in zip(row,rho)))>>bits)
    Fk=[mul(x,dot(a)) for x,a in zip(rho,z)]
    if positive:
        alpha,aux,tail,peak,ext=blocks
        beta=dot(ext)
        trace=dot(tail)
        tau=largest(peak)
        spectrum=[(706,beta)]
        for r,k,x,c,(g,v) in zip(rho,Fk,alpha,count,aux):
            a=k+mul(r,x)
            b=dot(g)+largest(v)
            h=isqrt((a-b)**2+4*k*b)+1
            spectrum.extend(((c,(a+b+h+1)//2),(c,b)))
        vm=max(tau,max(w for _,w in spectrum))
    else:
        spectrum=list(zip(count,Fk))
        vm=max(Fk)
    theta=min(57*unit*unit//(50*vm),220*unit)
    if theta<6*unit:return unit
    s=div(theta*theta,2*unit)
    y=sum(h*expneg(theta-mul(s,w)) for h,w in spectrum)
    if positive:y+=mul(mul(s,trace),expneg(theta-mul(s,tau)))
    return min(unit,div(102*y,100))


def solve(grid,blocks):
    knots=[F(i,256) for i in range(129)]+[F(i,128) for i in range(65,129)]+[F(i,32) for i in range(33,73)]
    assert len(knots)==233 and knots[-1]==F(9,4)
    result=[]
    outside=2*expneg(98*unit)
    for u,v in zip(knots,knots[1:]):
        pos,neg=(u*(2+u)*unit,u*(2-u)*unit)
        assert pos.denominator==neg.denominator==1
        x=y=outside
        tiny=u<F('.462')
        if u==0:
            x=y=unit
        else:
            for p,d,g,a in grid:
                x+=mul(evaluate(int(pos),p,g,True,blocks),a)
                if tiny:y+=mul(evaluate(int(neg),d,g,False,blocks),a)
        if not tiny:y=0
        result.append((u,v,min(unit,x),min(unit,y),min(unit,x+y)))
    return result


def tail(p):
    a=F(9,4)
    n=123+123**2+829-1
    assert n==16080 and 9*a*(a+2)>86
    assert (F('.081')/3+F('.185'))**2<F(1,18)
    assert F('.081')**2>F('.0065') and F('.185')**2>F('.034')
    h=18*(1+a)-(p-1)/a
    assert h>0 and F('2.718')**6>7*51
    return F(p*n*a**(p-1),h*F('2.718')**86)


def audit():
    exact,ext=data()
    prices=solve(*precompute(exact,ext))
    ref=json.loads((here.parent/'stein_op/checked.json').read_bytes())
    slack=F(1)
    for p in range(2,29,2):
        for i,name in enumerate(['positive','negative','op'],2):
            total=sum((r[1]**p-r[0]**p)*r[i] for r in prices)/unit
            if i!=3:total+=tail(p)
            assert total<=F(ref['order'][str(p)][name])**p,(p,name,float(total)**(1/p))
            slack=min(slack,1-total/F(ref['order'][str(p)][name])**p)
    def ceiling(x):
        r=rnd(x)*10**15
        t=div(r,unit)
        return str(t//10**15)+'.'+str(t%10**15).zfill(15)
    return dict(verified=42,precision_bits=bits,momenta=829,far_dimension=16080,
                min_relative_slack_floor_1e18=int(slack*10**18),
                split81=[dict(rep=k,n=sizes[k],D_upper=ceiling(exact[k][2]),
                          F_z0_unit_rho_upper=ceiling(sum(exact[k][-1][0].values())),
                          coherent_upper=ceiling(sum(exact[k][-1][3].values())))
                         for k in reps if K(k)==81])


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
