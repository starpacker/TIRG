"""Additional damping from the cubic force at moderate fields."""
from drift import F,sqrt,exp,phi,S,add,reps,orbit,lattice
from collections import Counter
from math import ceil
from pathlib import Path
from cost import run as base, up
import json
assert __debug__
def product():
    rows={i:Counter() for i in [*reps,(0,0,0)]}
    for i in rows:
        for j in [*S,(0,0,0)]:
            k=add(i,j)
            if k not in S:continue
            r=add(k,j)
            w=F(1,2*S[k])
            rows[i][i]+=w
            if orbit(r) in rows:rows[i][orbit(r)]+=w
    v={i:1 for i in rows}
    def step(x):return {i:sum(a*x[j] for j,a in row.items()) for i,row in rows.items()}
    for _ in range(100):
        y=step(v)
        v={i:max(1,ceil(a*10**16/max(y.values()))) for i,a in y.items()}
    y=step(v)
    cap=max(y[i]/v[i] for i in rows)
    assert cap<F('1.315')**2
    return dict(orbits=list(rows),vector=list(v.values()),cap=str(cap))
goal=F('.125')
tilt=F('.004')
LA=F('1.315')
def damping(lo,n):
    # R >= lo, N <= n, A <= 390. This is the only use of lo,n.
    if n>21 or not lo:return F()
    a=1-F('.168')*sqrt(n)
    b=1-F('.1928')*sqrt(n)-F('.1152')
    h=sqrt(1/lo)
    def ok(g):
        d=F('.5')-g/lo
        return d>=0 and b>=g and g<=F('.15') and d*(a-g*(LA**2+F(1,9)))>=(F('.202')+g*LA*h)**2
    l,u=0,151
    while u>l+1:
        i=(l+u)//2
        if ok(F(i,1000)):l=i
        else:u=i
    return F(l,1000)
def verify():
    specs=[(F('1.1'),F(),F('13.5')),(F('.55'),F('.13'),F(33))]
    rows=[]
    for a,b,k in specs:
        C=122*a+6372*b
        L=a-a*a
        D=b+F('.9514')*a-2*a*b
        E=F('.9676')*b-b*b
        assert D>0 and E>=0
        assert D+9*E+min(0,L)/9-C/1500>=F('.5')
        rows.append((a,b,k,C,L,D,E))
    assert specs[1][1]*1500/2>=specs[1][2]
    assert (1+tilt)*(4*F('.008')+4*goal/1500)+F('.01')/1500<F('.25')
    assert F('.04')*(9+sqrt(F(9,8)))<=F('.404')
    assert F('.04')*(F('3.82')+sqrt(F(1,8)))<=F('.168')
    assert F('4.5')*(1-F('.02')*(F('1.529')+2*sqrt(F(2,9)-F(1,81)))*sqrt(F(390)))>=F('.15')
    def dc(x):return -1230+965*x+250*x*x
    # Tilt term at R >= 1, including R >= 2.
    tail=max([tilt*(dc(2)+1230)*exp(F(-10),True)]+[tilt*max(0,dc(F(i+1,100)))*exp(-F(i,20),True) for i in range(100,200)])
    assert tail<=F('.01')
    for i in range(100):
        l,u=F(i,100),F(i+1,100)
        r=4*(goal-damping(l,u))
        v=r+sum((C+abs(L)+4*goal)*exp((a+b*81)/2-k,True) for a,b,k,C,L,D,E in rows)
        assert dc(u)+r<0
        v+=(dc(u)+r)*tilt*exp(-5*u,False)
        assert v<=0,(i,float(v))
    depth=leaves=0
    memo={}
    def visit(l,u,s,t,j):
        nonlocal depth,leaves
        l=max(l,s/81)
        u=min(u,t/9)
        s=max(s,9*l)
        t=min(t,81*u)
        if u<l or t<s:return
        if u<=21 and t<=390:
            key=(max(F(1),l),u)
            if key not in memo:memo[key]=damping(*key)
            r=4*(goal-memo[key])
        else:r=4*(goal+phi(t))
        value=r+tail+max(0,r)*tilt*exp(F(-5),True)
        for a,b,k,C,L,D,E in rows:
            drift=C-L*(l if L>=0 else u)-D*s-E*max(9*s,s*s/u if u else 0)
            upper=r+drift>0
            z=(a*u+b*t)/2-k if upper else (a*l+b*s)/2-k
            value+=(r+drift)*exp(z,upper)
        if value<=0:
            depth=max(depth,j)
            leaves+=1
            return
        assert j<52,(j,float(l),float(u),float(s),float(t),float(value))
        if 10*(u-l)>t-s:
            m=F(21) if l<21<u else (l+u)/2
            visit(l,m,s,t,j+1)
            visit(m,u,s,t,j+1)
        else:
            m=F(390) if s<390<t else (s+t)/2
            visit(l,u,s,m,j+1)
            visit(l,u,m,t,j+1)
    visit(F(),F(170),F(),F(1500),0)
    return dict(rate=str(2+2*goal),leaves=leaves,depth=depth,tilt=str(tilt),tail=str(tail),specs=[list(map(str,s)) for s in specs])
def run():
    prior=base()
    assert json.loads(Path(__file__).with_name('cost.json').read_text())==prior
    trial=verify()
    (a,b,k),(c,d,s)=[list(map(F,row)) for row in trial['specs']]
    assert not b and 2*a<F('9.5626') and c/9+d<=F('.2')
    v1=exp(-2*k,True)/(1-2*a/F('9.5626'))**61
    v2=exp(F('22.321')-s,True)
    prices={}
    for name,row in prior['cases'].items():
        m,n=map(F,[row['distance2'],row['distance4']])
        prices[name]=up(F(trial['rate'])/4*(m*sqrt(1+tilt)+sqrt(n)*(sqrt(v1)/2+sqrt(v2))))
    return dict(product=product(),drift=trial,first2=up(v1),second=up(v2),prices=prices)
if __name__=='__main__':print(json.dumps(run(),indent=1))
