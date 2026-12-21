"""Independently re-expand the new late adjoint terms through a monomial basis."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial as fac
from collections import Counter
from itertools import permutations,product
import json,sys
root=Path(__file__).resolve().parent.parent
assert __debug__
load=lambda path:json.loads((root/(path+'.json')).read_bytes())
data=load('late/prices')
params={k:F(v,10**15) for k,v in load('late/params').items()}
lat=load('late/combined')['full']['by_term']
q=dict(a=F('11.974'),c=F('47.974'),d=F('20.974'))
Q=sum(q[i] for i in 'acdd')
N=20
def power(v):
    n=len(v)-1
    return [comb(n,k)*sum((-1)**(k-j)*comb(k,j)*v[j] for j in range(k+1)) for k in range(n+1)]
def bern(p):
    return [sum(p[k]*F(comb(j,k),comb(N,k)) for k in range(j+1)) for j in range(N+1)]
def exp_up(z):
    assert 0<z<2
    return sum(z**k/fac(k) for k in range(65))+9*z**65/fac(65)
tot=Counter()
for i in 'ad':
    for p in range(4):
        tag=i+str(p)
        u=data['labels'][tag]
        P=power([params['pL'+i+str(p*N+j)]/100 if p*N+j<4*N else F() for j in range(N+1)])
        c=power([params['cL'+tag+'_'+str(j)] for j in range(N+1)])
        b=power([params['b'+tag+'_'+str(j)] if p<3 else F() for j in range(9)])+[F()]*(N-8)
        dp=[k*P[k] for k in range(1,N+1)]+[F()]
        for name,L in (('late',[z-w for z,w in zip(b,c)]),('late_R',[-w-v/250 for w,v in zip(c,P)]),('late_M',[y+Q*v/250+2*q[i]*w for y,v,w in zip(dp,P,c)])):
            tot[name]+=exp_up((Q-q[i])*(p+1)/250)*F(u[name])*sum(map(abs,bern(L)))/(N+1)
for name,val in sorted(tot.items()):
    print(name,float(val),lat[name], 'slack x10^-20', float((F(lat[name])-val)*10**20))
    assert 0<=F(lat[name])-val<=F(1,10**20)
sta=load('six/kernel')['stationary_coefficient']
ref=F(load('strong_static/stationary')['abs_upper'])
boundary=max(ref*abs(F(v)+(params['p0']+params['pLa0']+params['pLd0'])/100) for v in sta)
print('stat',float(boundary),lat['stat'])
assert 0<=F(lat['stat'])-boundary<=F(1,10**20)
vec=dict(a=(1,0,0),c=(1,2,0),d=(-1,-1,0))
rows={}
for i in 'acd':
    R=set()
    for p in permutations(range(3)):
        for h in product((-1,1),repeat=3):
            T={z:tuple(t*v[p[j]] for j,t in enumerate(h)) for z,v in vec.items()}
            if T[i]==vec[i]:R.add(tuple(T[z] for z in 'acd'))
    rows[i]={}
    for j,b in enumerate('acd'):
        if 'acdd'.count(b)>(b==i):
            U=Counter(row[j] for row in R)
            assert len(set(U.values()))==1
            rows[i][b]=len(U)
print(rows)
sys.path.insert(0,str(root/'decay_lag'))
from price import Q as terminal
force=load('strong_angular/force')
col=load('jac_cost/checked')['upper']
f=load('late_fields/checked')
more=load('joint_modes/checked')
old=load('orbit_new/prices')
shift=load('late/pairs')
def rt(a):
    from math import isqrt,ceil
    return F(isqrt(ceil(a*10**80)-1)+1,10**40)
for idx,i in enumerate('adc'):
    k=str(int(q[i]-F('2.974')))
    J=list(map(F,f['triple'][i]))
    for u in (3,4):
        J[u]=min(J[u],F(more[str(idx)+str(2*u)]['upper']),F(old[i+str(2*u)]['upper']))
    for p in range(4):
        L=data['labels'][i+str(p)]
        t=F(p+1,250)
        integral=sum((-q[i])**z*t**(z+1)/fac(z+1) for z in range(3))
        def bound(T):
            return min(rt(terminal(l,T,p+1,p)*J[6-l]) for l in range(2,5))
        fields=bound(shift['moments'][k]['2'])
        drift=bound([F(x)**2 for x in force[k]['rms']])
        rev=min(bound(shift['Dminus2'][i]),F(shift['labels'][i+str(p)]['late']))
        terms=[]
        for l in (2,3,4):
            cost=36*J[5-l]
            for b,nt in rows[i].items():
                cost+=F(('acdd'.count(b)-(b==i))**2,nt)*F(f['pair'][i+b][6-l])
            terms.append(2*integral*rt(terminal(l,col[k],p+1)*cost))
        for name,val in [('late_R',drift+min(terms)),('late_M',fields),('late',rev)]:
            assert F(L[name])>=val,(i,p,name,float(F(L[name])-val))
print('all 36 late prices checked')
