"""Rebuild weighted dissipation constraints with a different Bernstein basis."""
from fractions import Fraction as F
from itertools import product
from math import comb,lcm
from pathlib import Path
from functools import cache
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'strong_score'))
import source as src
assert __debug__
load=src.load
P=src.P
y=P({(1,0):F(1)})
v=P({(0,1):F(1)})
z=y+F('.824')
delta=F('.115')
U=y*y+delta*v
m=F('.66871')
S={i:9*sum(x*x for x in i) for i in product(range(-3,4),repeat=3) if sum(x*x for x in i)<=9}
def curvature():
    a=b=F()
    for i,k in S.items():
        if not k:continue
        # Omega[l+i,l] has coefficient .04*(k_{l+i}-k_l), up to sign.
        d=sum((t-h)**2 for j,h in S.items() if (t:=S.get(tuple(x+y for x,y in zip(j,i)))) is not None)
        assert F(d,625)==src.cp.d[i]
        a=max(a,F(k*k,d))
        b=max(b,F(k*k,d)/(1+m*k))
    c=1/(2*(1+9*m))
    assert (a,b,c)==(src.a,src.a1,src.a2)
    return a,b,c

def cut(A):
    n=len(A)
    if n==1:return (A,A)
    L,R=[],[]
    for i in range(n):
        L.append(tuple(z<<(n-1-i) for z in A[0]))
        R.append(tuple(z<<(n-1-i) for z in A[-1]))
        A=[tuple(x+y for x,y in zip(u,v)) for u,v in zip(A,A[1:])]
    return list(zip(*L)),list(zip(*R[::-1]))
def prove(A,h=0):
    if all(min(row)>=0 for row in A):return 1,h
    assert h<60 and min(A[0][0],A[-1][0],A[0][-1],A[-1][-1])>=0
    L,R=cut(A)
    n,l=prove(L,h+1)
    m,r=prove(R,h+1)
    return n+m,max(l,r)

def cone(W,sign,vertical):
    # R=x/(1-x). Chart 1: y=+-2R,delta V=4R² t.
    # Chart 2: y=+-2Rt,delta V=4R². t in [0,1].
    n=max(i+2*j for i,j in W)
    a=max(i if vertical else j for i,j in W)
    M=[[F() for _ in range(a+1)] for i in range(n+1)]
    for (i,j),p in W.items():
        r=i+2*j
        b=i if vertical else j
        c=p*(2*sign)**i*(4/delta)**j/comb(n,r)/comb(a,b)
        for h in range(b,a+1):M[r][h]+=c*comb(h,b)
    D=lcm(*(x.denominator for row in M for x in row))
    return prove([[int(x*D) for x in row] for row in M])

@cache
def generator(j,b,k):
    H=y*y+b*v
    Ly=-z-z**3/6-z*v/2+F('.02')*k*v
    Lv=244-2*(1+k)*v-z*z*v-v*v/3
    # Optimize the mean-zero square field once, then take the common spectral endpoint.
    cap=2+2*y*Ly+b*Lv+3*v/(4*b)*(-y/3-b*z+F('.02')*b*k)**2
    X=j*H**(j-1)*cap+4*j*(j-1)*H**(j-2)*(y*y+b*b*v)
    assert X==src.upper(j,b,0,k,False)
    return H**j,X/2

@cache
def raw(j,b):
    return sum(comb(j,l)*b**l*src.cp.raw(2*(j-l),l) for l in range(j+1))
def run():
    a,b,c=curvature()
    data=load('strong_score/source')
    nleaf=depth=0
    count=0
    for name,rows in load('strong_score/plan').items():
        K,p=map(int,name.split('_'))
        dim=sum(k==K for k in S.values())
        assert dim==src.mm.h.sized[K]
        total=F()
        for tag,*args,x in rows:
            x=F(x)
            assert x>=0
            if tag=='all':total+=x*F(load('joint/table')['V'][1])
            elif tag=='mode':total+=x*dim*F(load('six_defect/weighted')['mode'][str(K)][0]['upper'])
            else:
                j,h,s,e,f=map(F,args)
                assert tag=='power' and h>0 and e>0 and 0<f<=1 and s==0 and j in (2,3,4)
                j=int(j)
                total+=x*(raw(j,h)/4+j*j*((b+h*c)/f+h*a/e)*raw(j-1,h))
        charge=F(data['values'][name]['velocity2'])
        assert total/dim<=charge and charge-total/dim<F('1e-15')
        for target,k in product((True,False),(9,81)):
            W=-U**p if target else P(0)
            for tag,*args,x in rows:
                x=F(x)
                if tag=='all':W+=x
                elif tag=='mode':W+=x*target
                else:
                    j,h,s,e,f=map(F,args)
                    fee=(1+m*K)*(1-f) if target else min(1-e,(1+9*m)*(1-f))
                    G,L=generator(int(j),h,k)
                    W+=x*(fee*G-L)
            for sig,orient in product((-1,1),(True,False)):
                l,z=cone(W,sig,orient)
                nleaf+=l
                depth=max(depth,z)
                count+=1
    fresh=src.run(load('strong_score/plan'))
    assert json.loads(json.dumps(fresh))==data
    for name,row in fresh['values'].items():
        K,p=map(int,name.split('_'))
        key={9:'a',18:'d',45:'c'}[K]
        assert F(fresh['Dminus2'][key][p])==min(map(F,row['costs'].values()))
    return dict(labels=len(data['values']),charts=count,leaves=nleaf,depth=depth,
                constants=list(map(str,(a,b,c))),data_matches=True)
if __name__=='__main__':print(json.dumps(run(),indent=1))
