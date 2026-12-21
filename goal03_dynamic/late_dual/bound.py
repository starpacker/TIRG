"""Forward-only upper charges for the reverse/forward defect product."""
from pathlib import Path
from fractions import Fraction as F
from math import ceil,factorial as fac
from functools import cache
from itertools import permutations,product
from collections import Counter
from runpy import run_path
import json
assert __debug__
here=Path(__file__).resolve().parent
def read(n):return json.loads((here.parent/(n+'.json')).read_bytes())
Q=run_path(str(here.parent/'decay_lag/price.py'))['Q']
data=read('late/prices')
matrix=read('burn_stein/burn_prices')['fields']
old=read('late/combined')['full']
angular=read('strong_angular/force')
force=read('strong_score/force')
static=read('late_dual/row')
early=read('strong_score/early')
for k,t in read('joint_forces/force_checked').items():
    name=k[1:-1]
    j=int(k[-1])
    if k[0]=='4':
        arr=force['high'][dict(a='9',d='18',c='45')[name]]['4']
        arr[j]=str(min(F(arr[j]),F(t['upper'])))
    else:
        row=force[{'2':'two','3':'one'}[k[0]]][name][j]
        row['upper']=str(min(F(row['upper']),F(t['upper'])))
columns=read('jac_cost/checked')['upper']
slopes={F(w['max_lag']):w['J_slope'] for w in read('grad_y_ext/slopes')}
K=dict(a='9',d='18',c='45')
N=dict(a=6,d=12,c=24)
q={a:F(k)+F('2.974') for a,k in K.items()}
def out(x):
    n=ceil(x*10**18)
    return f'{n//10**18}.{n%10**18:018d}'
@cache
def rt(x,p=2):
    if not x:return F()
    assert x>0
    k=ceil(float(x)**(1/p)*10**22)
    while F(k,10**22)**p<x:k+=max(k//10**14,1)
    return F(k,10**22)
@cache
def exp(x):
    assert 0<=x<=2
    return sum(x**n/fac(n) for n in range(21))+2*x**21/fac(21)
def arr(x):return list(map(F,x))
@cache
def drift(i):
    a=angular[K[i]]
    return [min(F(x),F(y))**2 for x,y in zip(a['rms'],a['old_rms'])]
@cache
def DD(i,n,lag):return Q(n,drift(i),lag)
@cache
def D4(i,lag):return Q(1,force['high'][K[i]]['4'],lag)
@cache
def X(i,n,p,lag):
    table=static['fourth'][K[i]] if p==4 else data['moments'][K[i]][str(p)]
    return Q(n,table,lag)
@cache
def grouped(i,m,d,p,lag):
    n=4 if p==6 else 3
    a=X(i,n,p,lag)
    key=f'{K[i]}-{m}-{d}-{p}'
    if key in matrix:a=min(a,Q(n,matrix[key],lag))
    return a
def num(i,j):
    # Signed directions of i given j, for two different nonopposite labels.
    return 1 if i==j else 24//N[j]

@cache
def groups(part):
    b={}
    for p in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            def unsigned(v):
                x=tuple(signs[j]*v[p[j]] for j in range(3))
                return min(x,tuple(-a for a in x))
            L=dict(zip('acdvz',map(unsigned,((1,0,0),(1,2,0),(-1,-1,0),(0,1,0),(0,0,1)))))
            b.setdefault(tuple(L[a] for a in part),[]).append(L)
    return list(b.values())
@cache
def stats(part,i,tag):
    ratios=[];counts=set()
    for B in groups(part):
        joint=Counter((L[i],tuple(L[b] for b in tag)) for L in B)
        a=Counter(L[i] for L in B)
        b=Counter(tuple(L[u] for u in tag) for L in B)
        assert len(set(b.values()))==1
        counts.add(2*len(b))
        ratios += [F(len(B)*w,a[I]*b[Y]) for (I,Y),w in joint.items()]
    assert len(counts)==1
    return max(ratios),counts.pop()
@cache
def boundary(j,tlag):
    h=arr(data['moments'][K[j]]['0'])
    pay=[min(rt(drift(j)[u]*h[2*r-u]) for u in range(5) if 0<=2*r-u<=4) for r in range(4)]
    return min(Q(3,pay,tlag),abs(F(early[j]['center']))+
               F(early[j]['rows'][tlag-1]['force']))

@cache
def price(i,j,Xlag,Tlag,dt,rem):
    (k,x,e),(l,y,f)=rem
    def option(i,j,Xlag,Tlag,k,x,e,l,y,f):
        p=[]
        for s in ('','a','d','c','v','z','av'):
            B,n=stats(s,i,j)
            U,m=stats(s,i,l)
            _,a=stats(s,i,k)
            p.append(rt(B*U*D4(j,Tlag),4)*rt(grouped(k,a,1,8,x)*grouped(l,m,2,8,y),8))
            if e==1:
                E,_=stats(s,i,j+k)
                A=Q(1,[t['upper'] for t in force['one'][j+k]],Tlag)
                p.append(rt(E*A,3)*rt(grouped(l,m,1,6,y),6))
        if e==f==1:
            pair=Q(2,[t['upper'] for t in force['two'][i+j]],Tlag)
            p.append(rt(pair))
        return min(p)*rt(DD(i,4,Xlag))
    d=min(option(i,j,Xlag,Tlag,k,x,e,l,y,f),option(i,j,Xlag,Tlag,l,y,f,k,x,e),
          option(j,i,Tlag,Xlag,k,x,-e,l,y,-f),option(j,i,Tlag,Xlag,l,y,-f,k,x,-e))
    row=2*min(rt(Q(p,static['rows'][K[j]],Tlag)/num(i,j))*
              rt(X(k,6-p,4,x)*X(l,6-p,4,y),4) for p in (2,3,4))
    g=F(dt,250)
    off=2*min(rt(Q(p,static['off'][i+j],Tlag))*rt(X(k,6-p,4,x)*X(l,6-p,4,y),4)
              for p in (2,3,4))
    off+=2*rt(Q(4,static['rows'][K[j]],Tlag))*rt(g)*rt(Q(1,columns[K[i]],Xlag),4)*rt(X(k,3,8,x)*X(l,3,8,y),8)
    row=min(row,off)
    def tangent(z,a,r):
        return 2*g*rt(Q(4,columns[K[i]],Xlag)/num(z,i))*rt(D4(j,Tlag)*X(a,3,4,r),4)
    field=(e!=-1)*tangent(k,l,y)+(f!=-1)*tangent(l,k,x)
    zer=12*F(Xlag,250)*F(slopes[F(Xlag,250)][K[i]]['slope'])
    zer*=rt(DD(j,3,Tlag))*rt(X(k,3,6,x)*X(l,3,6,y),6)
    return d,row,field,zer

@cache
def exp_integral(w):
    return (exp(w)-1)/w if w else F(1)

def process(t,v=F(),w=F(1)):
    i,j=t['pair']
    x=t['x']+1
    T=x-t['t']-int(t['kind']=='t_high')
    dt=min(t['t']+1,x)
    legs=[(i,x,0)]
    for k,l in t['rem']:
        legs.append(('acd'[k],x-l if l>=0 else T,l))
    parts=[]
    for p,(a,r,f) in enumerate(legs):
        if f<0:continue
        ds=dt-f
        val=price(a,j,r,T,ds,tuple((b,R if e<0 else min(r,R),1 if e<0 else (-1 if e<=f else 0))
                           for k,(b,R,e) in enumerate(legs) if k!=p))
        parts.append((a,ds,val))
    if t['kind']=='middle':
        parts=[(a,ds+w-1-(v if ds==dt else 0),val) for a,ds,val in parts]
        dt=dt+w-1-v
    elif w!=1:
        dt=dt+w-1
        parts=[(a,dt,val) for a,ds,val in parts]
    W=sum(q[a]*F(ds,250) for a,ds,vv in parts)
    # Each middle slot starts at fixed positive relative integer f and moves until t.
    # The log is convex. Bound the kernel by the exponential of the secant.
    l=exp(W)*boundary(j,T)
    for a,ds,vv in parts:
        start=W*(dt-ds)/dt if dt else F()
        l+=exp(start)*exp_integral(W-start)*sum(vv)*F(ds,250)
    return [*parts[0][2],2*q[i]*l]
@cache
def weights(r,m):
    # Fractions under the two decreasing exponentials e^(-h q v), e^(-h q(1-w)).
    assert 0<r<=110
    def term(k):
        x=F(r*(m-k),250*m)
        return sum(x**i/fac(i) for i in range(21))
    return [exp(F(r*(m-z),250*m))/sum(term(a) for a in range(m)) for z in range(m)]
def average(t,m=4):
    if t['kind']!='middle':return process(t)
    i,j=t['pair']
    R=q[i]+sum(q['acd'[u]] for u,r in t['rem'] if r==0)
    B=q[j]+sum(q['acd'[u]] for u,r in t['rem'] if r<0)
    terms=[F()]*5
    for a,y in enumerate(weights(R,m)):
        for b,w in enumerate(weights(B,m)):
            for c,v in enumerate(process(t,F(a,m),F(m-b,m))):
                terms[c]+=y*w*v
    return terms
def triangles(info):
    import sys
    sys.path.insert(0,str(here.parent/'collapse'))
    import transport as tri
    table=tri.faces(tri.pieces()[0])
    params=read('late/params')
    changed=0
    total={}
    for n,t in enumerate(info):
        if t['kind']=='middle':continue
        hx=t['kind']=='x_high'
        key=t['pair'],tuple(map(tuple,t['rem'])),t['x'],t['t'],hx
        orig,d,err=tri.coefficients(table[key])
        c={k:F(v,d) for k,v in orig.items()}
        i,j=t['pair']
        moved=all(a<0 for m,a in t['rem']) and t['x']<3
        if moved:
            changed+=1
            A,eps=tri.matrix(i,t['t'],hx)
            assert set(c)==set(A)
            b=[F(params.get(f"b{i}{t['x']}_{a}",0),10**15) for a in range(tri.M+1)]
            mult=2 if j=='d' and i!='d' else 1
            err+=mult*eps*max(map(abs,b))
            for k in c:c[k]-=mult*sum(u*v for u,v in zip(A[k],b))
        N=tri.N
        assert len(c)==(N+1)*(N+2)//2
        def rho(key):
            a,r=key
            return F(a+1+(0 if hx else r+1),N+3)
        variation=(sum(map(abs,c.values()))/len(c)+err)/2
        assert variation<=F(old['variation'][str(n)])
        upper=(sum(abs(v)*rho(k) for k,v in c.items())/len(c)+err)/2
        total[n]=moved,upper/variation
    assert changed==45
    return total

def run():
    rows=[]
    new=F();past=F();fixed=F()
    weights=triangles(read("collapse/two")["rows"])
    for n,t in enumerate(read('collapse/two')['rows']):
        trial=average(t)
        improved=trial
        if n in weights:
            moved,e=weights[n]
            assert 0<=e<=1
            improved=[(1-e)*a+e*b for a,b in zip(process(t,w=F()),trial)]
            if not moved:trial=improved
        prev=F(data['pairs'][n]['drift'])
        value=min(sum(trial),prev)
        variation=F(old['variation'][str(n)])
        value=min(prev,F(out(value)))
        fvalue=min(value,F(out(sum(improved))))
        new+=value*variation
        fixed+=fvalue*variation
        past+=prev*variation
        rows.append(dict(items=list(map(out,trial)),old=data['pairs'][n]['drift'],upper=out(value) if value<prev else data['pairs'][n]['drift'],fixed=out(fvalue) if fvalue<prev else data['pairs'][n]['drift'],
                         gain=out((prev-value)*variation)))
    assert len(rows)==344
    return dict(improved=sum(F(t['gain'])>0 for t in rows),upper=out(new),fixed=out(fixed),
                past=out(past),sector=out(F(old['sector_upper'])-F(old['by_term']['drift'])+fixed+F(1,10**20)),
                rows=rows)
if __name__=='__main__':print(json.dumps(run(),indent=2))
