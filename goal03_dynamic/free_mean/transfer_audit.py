"""Primal, pointwise replay of the common mass cancellation. No LP or sampling."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb,ceil
from pathlib import Path
from runpy import run_path
import json,sys

assert __debug__
here=Path(__file__).resolve().parent
check=run_path(str(here/'combine.py'))
s=check['sub']
def read(k):
    return json.loads((here.parent/(k+'.json')).read_bytes())
data=read('free_mean/prices')
rec=read('free_mean/combined')
small=read('common_mass/early')
order='acd'
N,M=20,8
assert N==s.m.N and s.m.B==8 and s.m.scale==10**15
assert s.m.h==F(1,250) and s.m.Q==F('101.896')
assert check['order']==order

def ceil20(x):
    return F(ceil(x*10**20),10**20)
def compare(x,d):
    assert ceil20(x)==F(d),(float(x),d)

@cache
def blossom(a,n):
    # Bernstein coefficients on [a/8,(a+1)/8]. Polarize at n copies
    # of the right endpoint and 20-n copies of the left endpoint.
    c=[1]
    for t in [a+1]*n+[a]*(N-n):
        c=[(M-t)*x+t*y for x,y in zip(c+[0],[0]+c)]
    assert min(c)>=0 and sum(c)==M**N
    return c

def cells(v):
    assert len(v)==N+1
    ans=[[sum(k*x for k,x in zip(blossom(a,n),v))/M**N
          for n in range(N+1)] for a in range(M)]
    assert sum(map(sum,ans))==M*sum(v)
    return ans

def value(u,r,R,T):
    assert sum(u)==0
    return sum(abs(x-y)*a+abs(y)*b for x,y,a,b in zip(r,u,R,T,strict=True))

def primal(r,R,T):
    # Fix two breakpoints of the piecewise affine objective on sum u=0.
    # Every listed point is feasible, so even a non-optimal minimum is safe.
    assert len(r)==3
    best=None
    for j in range(3):
        k,l=(j+1)%3,(j+2)%3
        for x,y in product((F(),r[k]),(F(),r[l])):
            u=[F()]*3
            u[j],u[k],u[l]=-x-y,x,y
            t=value(u,r,R,T)
            if best is None or t<best[0]:
                best=t,u
    return best

def trial(name,late_prices):
    par=read('free_mean/controls' if name=='new' else 'linked_lag/weighted_params')
    row=rec[name]
    sub=row['cells']
    assert sub['cells']==M
    raw=rec['full'] if name=='new' else read('linked_lag/weighted')['full']
    if '--full' in sys.argv:
        m,pr=s.configure(data)
        basic=m.run(pr,par)['full']
        assert basic['sector_upper']==sub['prior']
        assert raw['variation']==basic['variation']
    def get(k):return F(par.get(k,0),10**15)
    def elevated(key,n):
        # Multiply each degree-eight basis term by (t+(1-t))^12.
        return sum(get(key+str(j))*comb(8,j)*comb(12,n-j)
                   for j in range(max(0,n-12),min(8,n)+1))/comb(20,n)
    origin=total=mass=shifted=mid=mid2=prior=F()
    active=count=0
    before,after=Counter(),Counter()
    for p in range(4):
        r=[]
        R,T,C=[],[],[]
        for i in order:
            tag=i+str(p)
            a=data['labels'][tag]
            b=small[i]['rows'][p]
            R.append(F(a['radius']))
            T.append(F(b['radius']))
            C.append(F(a['center']))
            assert 0<T[-1] and 0<R[-1] and C[-1]==F(small[i]['center'])
            # These three numbers were rounded separately. The certified
            # input is radius=ceil20(force_exact+gradient_exact).
            assert 0<=F(b['force'])+F(b['gradient'])-T[-1]<=F(1,10**20)
            assert get('p80')==get('pLa80')==get('pLd80')==0
            h=F('acdd'.count(i),25000)
            r.append([-get('c'+tag+'_'+str(n))-h*get('p'+str(p*N+n))
                      -(elevated('bR'+tag+'_',n) if p<3 and i!='c' else F())
                      for n in range(N+1)])
            if i=='c':continue
            q={'a':F('11.974'),'d':F('20.974')}[i]
            P=[get('pL'+i+str(p*N+n))/100 for n in range(N+1)]
            dP=[N*(y-x) for x,y in zip(P,P[1:])]
            c=[get('cL'+tag+'_'+str(n)) for n in range(N+1)]
            series={'late':[],'late_R':[],'late_M':[]}
            for n in range(N+1):
                B,D=[elevated(prefix+tag+'_',n) if p<3 else F() for prefix in ('b','bR')]
                der=(n*dP[n-1]+(N-n)*dP[n%N])/N
                series['late'].append(B-c[n])
                series['late_R'].append(D-c[n]-P[n]/250)
                series['late_M'].append(der+F('101.896')*P[n]/250+2*q*c[n])
            for k,v in series.items():
                before[k]+=F(a[k])*sum(abs(x)*s.moment(i,p,n) for n,x in enumerate(v))
                if late_prices is None:continue
                for j,w in enumerate(cells(v)):
                    after[k]+=late_prices[i,p*M+j,k]*sum(
                        abs(x)*s.expense(i,p,j,M,n) for n,x in enumerate(w))
        for n,v in enumerate(zip(*r)):
            x,y=[get('bMass'+i+str(p)+'_'+str(n)) for i in 'ac']
            u=[x,y,-x-y]
            prior+=sum(abs(t)*a for t,a in zip(v,R))/(N+1)
            origin+=sum(abs(t-w)*a for t,w,a in zip(v,u,R))/(N+1)
            mass+=sum(abs(t)*a for t,a in zip(u,T))/(N+1)
            mid+=sum((t-w)*a+w*a for t,w,a in zip(v,u,C))/(N+1)
        tab={(i,p):(a,b) for i,a,b in zip(order,R,T)}
        for group in zip(*(cells(v) for v in r)):
            for v in zip(*group):
                best,u=primal(v,R,T)
                old=sum(abs(t)*a for t,a in zip(v,R))
                assert best==check['minimum'](tab,p,v)<=old
                active+=int(best<old)
                count+=1
                total+=old/(M*(N+1))
                shifted+=best/(M*(N+1))
                mid2+=sum((t-w)*a+w*a for t,w,a in zip(v,u,C))/(M*(N+1))
    assert count==4*M*(N+1) and 0<active<=count
    assert mid==mid2==F(raw['center'])
    assert total<=prior and shifted<=origin+mass
    if name=='new':
        compare(origin,raw['by_term']['ibp'])
        compare(mass,raw['by_term']['reduced'])
        for k,x in before.items():compare(x,raw['by_term'][k])
        assert abs(F(sub['prior'])-prior+origin+mass-F(raw['sector_upper']))<F(1,10**20)
    for k,x in after.items():compare(x,sub['endpoint'][k])
    compare(total,sub['endpoint']['ibp'])
    compare(total,row['earlier'])
    compare(shifted,row['reduced'])
    # Reconstruct the endpoint change and both outward roundings.
    other=F(sub['prior'])-prior-sum(before.values())
    split=F(sub['sector_upper'])
    if late_prices is None:
        # Each archived late endpoint is rounded up by less than 1e-20.
        # Check consistency of the intermediate split, then replay the
        # common mass subtraction exactly from that archived upper bound.
        y=other+sum(F(sub['endpoint'][k]) for k in before)+total
        assert -F(3,10**20)<split-y<F(1,10**20)
    else:
        compare(other+sum(after.values())+total,split)
        assert other+sum(after.values())+shifted<=F(row['sector_upper'])
    final=split-total+shifted
    compare(final,row['sector_upper'])
    return dict(points=count,strict=active,saved_down=str((total-shifted)*10**20//1),
                sector_upper=row['sector_upper'])

def run():
    fees=None
    if '--full' in sys.argv:
        fees=s.local(data,M,read('free_mean/direct'),read('free_mean/jac')['checked']['upper'],
                     read('free_mean/terminal'))
    result={k:trial(k,fees) for k in ('old','new')}
    assert min(F(r['sector_upper']) for r in result.values())==F(rec['sector_upper'])
    assert not rec['gate_D'] and not rec['reopen']
    return dict(unit='1e-20',trials=result)

if __name__=='__main__':print(json.dumps(run(),indent=1))
