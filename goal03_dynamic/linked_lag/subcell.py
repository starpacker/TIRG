"""Posterior integration on shorter lag intervals, preserving the fixed signed controls."""
from weight import m,configure,load,moment,F,fac,prod,cache,json,sys,here,L
from math import comb,ceil
from collections import defaultdict
from pathlib import Path
sys.path.insert(0,str(here.parent/'decay_lag'))
from runpy import run_path
Q=run_path(str(here.parent/'decay_lag/price.py'))['Q']
N=m.N
assert __debug__ and N==20
def rounded(x,d=10**30):return F(ceil(d*x),d)
@cache
def expense(i,p,a,M,n):
    # Integrate e^(h(Q-qi)z) B_n^N(M(z-p)-a) on the a-th interval.
    r=m.h*(m.Q-m.q[i])
    base=r*(p+F(a,M));s=r/M
    assert 0<=base<2 and s<=F(2,5)
    x=sum(base**k/fac(k) for k in range(35))+2*base**35/fac(35)
    b=sum(s**k/fac(k)*F(comb(n+k,k),comb(N+k+1,k)) for k in range(21))+2*s**21/fac(21)
    return rounded(x*b/((N+1)*M))

def child(v):
    # de Casteljau at the midpoint in exact arithmetic.
    left=[v[0]];right=[v[-1]]
    while len(v)>1:
        v=[(x+y)/2 for x,y in zip(v,v[1:])]
        left.append(v[0]);right.append(v[-1])
    return [left,right[::-1]]
def dyadic(v,M):
    assert M&(M-1)==0 and M>0
    rows=[v]
    while len(rows)<M:rows=[w for r in rows for w in child(r)]
    assert sum(map(sum,rows))==M*sum(v)
    return rows

def rt(x):
    from math import isqrt
    return F(1+isqrt(ceil(x*10**48)-1),10**24) if x else F()

def local(data,M,fields=None,cols=None,more=None):
    # Any new scalar prices must cover the same original stationary process.
    f=fields or load('tilted/direct')
    cols=cols or load('tilted_jac/checked')['upper']
    more=more or load('tilted/terminal')
    old=load('orbit_new/prices')
    prices={}
    for i,k in [('a','9'),('d','18')]:
        idx='adc'.index(i)
        J=list(map(F,f['triple'][i]))
        for u in [3,4]:
            J[u]=min(J[u],F(more[str(idx)+str(2*u)]['upper']),F(old[i+str(2*u)]['upper']))
        force=[F(x)**2 for x in data['force_rms'][k]]
        field=list(map(F,data['moments'][k]['2']))
        col=list(map(F,cols[k]))
        rev=list(map(F,data['Dminus2'][i]))
        gradient={}
        for j in (2,3,4):
            cost=36*J[5-j]
            count={'a':{'c':4,'d':4},'d':{'a':2,'c':2,'d':1}}
            for b,n in count[i].items():
                cost+=F(('acdd'.count(b)-(b==i))**2,n)*F(f['pair'][i+b][6-j])
            gradient[j]=cost
        for a in range(4*M):
            left=F(a,M);right=left+F(1,M)
            p=a//M
            cap=data['labels'][i+str(p)]
            def price(v):
                return min(rt(Q(j,v,right,left)*J[6-j]) for j in (2,3,4))
            # ||J_{s,t}|| <= exp(-(s-t)); Taylor to degree 4 for the positive time integral.
            h=right/250
            q=m.q[i]
            kt=(q-1)*h
            assert kt>0 and 0<h<1 and q*(1-kt)>1
            area=h*(1-h+h*h/2)*sum((-kt)**j/fac(j+1) for j in range(5))
            cost=2*area*min(rt(Q(j,col,right)*gradient[j]) for j in (2,3,4))
            for key,x in [('late',price(rev)),('late_R',price(force)+cost),('late_M',price(field))]:
                prices[i,a,key]=min(rounded(x),F(cap[key]))
    return prices

def finish(data,params,result,M=8,links=True,fields=None,cols=None,more=None):
    # Replace only the scalar endpoint fees. All other components are preserved.
    _,pr=configure(data,links)
    control=defaultdict(F,{k:F(v,m.scale) for k,v in params.items()})
    control['']=1
    keygroups=defaultdict(list)
    direct=defaultdict(F)
    for w,c,a,kind in m.relation(pr):
        if kind not in ('late','late_R','late_M','ibp'):continue
        x=m.dot(control,a)
        direct[kind]+=abs(x)*w
        pre='c' if kind=='ibp' else 'cL'
        k,=[s for s in a if s.startswith(pre)]
        i,p,n=k[len(pre)],int(k[len(pre)+1]),int(k.split('_')[1])
        arr=keygroups[i,p,kind]
        assert len(arr)==n
        arr.append(x)
    assert len(keygroups)==36
    old=result['full']['by_term']
    for key,num in direct.items():assert F(old[key])>=num>F(old[key])-F(1,10**20)
    fees=local(data,M,fields,cols,more)
    total=defaultdict(F)
    for (i,p,key),v in keygroups.items():
        assert len(v)==N+1
        for a,row in enumerate(dyadic(v,M)):
            if key=='ibp':
                unit=F(pr['labels'][i+str(p)]['radius'])
                total[key]+=unit*sum(map(abs,row))/(M*(N+1))
            else:
                total[key]+=fees[i,M*p+a,key]*sum(abs(y)*expense(i,p,a,M,n) for n,y in enumerate(row))
    before=F(result['full']['sector_upper'])
    after=before+sum(total.values())-sum(direct.values())
    return dict(cells=M,prior=str(result['full']['sector_upper']),
                endpoint={k:m.out(v) for k,v in total.items()},sector_upper=m.out(after))

if __name__=='__main__':
    src=load('diagonal_force/prices')
    name='plain' if '--plain' in sys.argv else 'weighted'
    r=finish(src,load('linked_lag/'+name+'_params'),load('linked_lag/'+name),links=name!='plain')
    print(json.dumps(r,indent=1))
