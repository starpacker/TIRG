"""Independent 1D verification. No imports of the propagation or pricing modules."""
from fractions import Fraction as F
from collections import Counter,defaultdict
from math import factorial,comb,ceil
from pathlib import Path
from functools import cache
import json
assert __debug__
here=Path(__file__).resolve().parent
def load(k):return json.loads((here.parent/(k+'.json')).read_bytes())
I='acd'
slots='acdd'
q=dict(a=F('11.974'),d=F('20.974'),c=F('47.974'))
Q=sum(q[i] for i in slots)
h=F(1,250)
D=250000
S=10**38
N=20
pars=load('balance/params')
prices=load('balance/prices')
target=load('balance/move')
def dec(x,places=20):
    n=ceil(x*10**places)
    return ('-' if n<0 else '')+str(abs(n)//10**places)+'.'+str(abs(n)%10**places).zfill(places)
def terms():
    # For z=p+l, integrate x=j+u over 0<u<l and l<u<1, y=x-z.
    table=defaultdict(Counter)
    groups=load('six_review/cuts')['groups']
    assert len(groups)==60
    for row in groups:
        j=row['cell']
        for p in range(j+1):
            for lower in [True,False]:
                ym=j-p-int(lower)
                if ym<0:continue
                active=[]
                const=xvar=0
                for i,v in zip(slots,row['history'],strict=True):
                    k=int(1000*q[i])
                    if v==-1:
                        const-=k*p
                        continue
                    if v<=ym:active.append(i)
                    sign=1 if v<=ym else -1
                    const-=k*sign*(j-p-v)
                    xvar-=k*sign
                zvar=-xvar-sum(int(1000*q[i]) for i,v in zip(slots,row['history']) if v==-1)
                for start,b,c in row['exponents']:
                    a=const-start-b
                    slope=xvar+b
                    for i in active:
                        v=h*F(c)
                        r=table[i,p]
                        if slope==0:
                            if not lower:r[a,zvar,0]+=v
                            r[a,zvar,1]+=v if lower else -v
                        else:
                            fix=v*F(D,slope)*(1 if lower else -1)
                            r[a,zvar+slope,0]+=fix
                            r[a+(0 if lower else slope),zvar,0]-=fix
    return table

@cache
def et(t):
    assert abs(t)<=3*D and 27*F(3**57,factorial(57))<1/F(S)
    return sum(F(t**j,D**j*factorial(j)) for j in range(57))*S//1

def powers(values):
    n=len(values)-1
    return [sum(comb(n,i)*comb(n-i,k-i)*(-1)**(k-i)*values[i] for i in range(k+1))
            for k in range(n+1)]
def bern(v):
    return [sum(F(comb(j,i),comb(N,i))*t for i,t in enumerate(v[:j+1])) for j in range(N+1)]
def variation(v):return sum(map(abs,bern(v)))/F(N+1)
def multiply(v,w):
    return sum(x*y/F(1+i+j) for i,x in enumerate(v) for j,y in enumerate(w))
def mix(*rows):
    return [sum(a*v[j] for a,v in rows if j<len(v)) for j in range(max(len(v) for a,v in rows))]
def deriv(v):return [j*x for j,x in enumerate(v) if j]

def compute(raw):
    v=[0]*(N+1)
    e=F()
    for (a,b,k),w in raw.items():
        if not w:continue
        assert abs(b)*2<=D and k in (0,1)
        for t in range(N-k+1):
            v[t+k]+=(w*et(a)*b**t)//(D**t*factorial(t))
        tail=54*F(abs(b),D)**(N-k+1)/factorial(N-k+1)
        e+=abs(w)*(tail+F(4,S))+F(N+1,S)
    return [F(c,S) for c in v],e

@cache
def blocks():
    tab=terms()
    prior=load('collapse/kernels')['forward']
    blocks={}
    for a in I:
        for p in range(4):
            v,e=compute(tab[a,p])
            mean=multiply(v,[1])
            lo,hi=map(F,prior[a]['rows'][p]['signed'])
            assert lo<=mean-e<=mean+e<=hi
            blocks[a,p]=v,e
    return blocks

def check(name,raw=False):
    original=name=='unmoved'
    p_on=name=='full'
    A,C=map(F,load('six/kernel')['stationary_coefficient'])
    stat=F(load('joint/lag')['stationary'])/A
    assert stat>=F(load('six_static2/checked')['abs_upper'])
    P=[F(pars['p'+str(i)],10**17) if p_on else F() for i in range(4*N)]+[F()]
    total=defaultdict(F)
    total['stat']=stat*max(abs(A+P[0]),abs(C+P[0]))
    center=F()
    sign_test=P[0]
    signed=defaultdict(F)
    for p in range(4):
        V=powers(P[p*N:p*N+N+1])
        common=mix((1,deriv(V)),(h*Q,V))
        # Formal test M(z)=1+z+z^3, R_c=1, R_d=z. Solve for R_a.
        M=[1+p+p**3,1+3*p*p,3*p,1]
        R={'c':[1],'d':[p,1]}
        R['a']=mix((Q,M),(-1/h,deriv(M)),(-1,R['c']),(-2,R['d']))
        for i in I:
            tag=i+str(p)
            L=prices['labels'][tag]
            original_v,e=blocks()[i,p]
            c=[F(pars['c'+tag+'_'+str(j)],10**15) if not original else F() for j in range(N+1)]
            b=[F(pars.get('b'+tag+'_'+str(j),0),10**15) if not original else F() for j in range(9)]
            material=powers(c)
            early=mix((1,original_v),(-1,powers(b)),(-1,material))
            total['early']+=F(L['early'])*(variation(early)+e)
            common=mix((1,common),(2*q[i],material))
            ibp=mix((-1,material),(-h*slots.count(i),V))
            total['ibp']+=F(L['radius'])*variation(ibp)
            integral=multiply(ibp,[1])
            signed[i]+=integral
            center+=F(L['center'])*integral
            # Remove the b shift separately before testing the integration by parts.
            base=mix((1,early),(1,powers(b)),(-1,original_v))
            sign_test+=multiply(base,mix((2*q[i],M),(-1,R[i])))+multiply(ibp,R[i])
            t=int(1000*(Q-q[i])*(p+1))
            total['late']+=F(L['late'])*sum(map(abs,b))*F(et(t)+2,9*S)
        sign_test+=multiply(common,M)
        total['common']+=F(prices['common'][str(p)])*variation(common)
    assert sign_test==0
    ref=target[name]
    assert center==F(ref['center'])
    for k,v in total.items():
        assert dec(v)==ref['by_term'][k],(name,k,dec(v),ref['by_term'][k])
    assert len(total)==5
    if raw:return sum(total.values()),center
    return dict(P0=str(P[0]),test_remainder=str(sign_test),signed_R={k:str(v) for k,v in signed.items()},
                center=str(center),fees={k:dec(v) for k,v in total.items()})
def run():
    return {k:check(k) for k in ('full','omit_p_same_controls','unmoved')}
if __name__=='__main__':
    print(json.dumps(run(),indent=2))
