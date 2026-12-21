"""Independent Gram and polynomial checks for the translated score."""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter,defaultdict
from itertools import product,permutations,combinations,combinations_with_replacement
from math import isqrt
from importlib.util import spec_from_file_location,module_from_spec
import sys,json
here=Path(__file__).resolve().parent
spec=spec_from_file_location('base_check',here.parent/'density_gauge'/'audit.py')
a=module_from_spec(spec)
spec.loader.exec_module(a)
assert __debug__
case='2'if '--new'in sys.argv else ''
def read(z):return json.loads((here/(z+case+'.json')).read_bytes())
m=F('2.974')
Y=F('.824')
g=read('gram')
w,L,C,charge,T=[F(g[v])for v in ('w','L','C','charge','T')]
assert w>0 and C==35 and L>0 and charge==4 and T==30
lam=F(g['lam'])
assert 0<lam<2
def k(x):return 9*sum(i*i for i in x)
def inv(x):return tuple(-j for j in x)
def add(x,y):return tuple(i+j for i,j in zip(x,y))
def delta(v):return 4*w*v/(m+v)**2
modes=[x for x in product(range(-3,4),repeat=3)if k(x)<=81]
maps=[{x:tuple(x[i]*j for i,j in zip(p,s))for x in modes}for p in permutations(range(3))for s in product([-1,1],repeat=3)]
def orbit(word):
    return min(tuple(sorted(d[v]for v in word))for d in maps)
def pivots(A):
    # Positive definite lower perturbation from a coarse rational grid
    n=len(A)
    den=10**12
    q=[[int(round(t*den))-n*(i==j)for j,t in enumerate(row)]for i,row in enumerate(A)]
    assert q==list(map(list,zip(*q)))
    prev=1
    while q:
        x=q.pop()
        assert x[-1]>0
        for i,row in enumerate(q):
            y=row.pop()
            for j,b in enumerate(row):
                row[j],rem=divmod(b*x[-1]-y*x[j],prev)
                assert not rem
        prev=x[-1]
    return n
def tensor():
    by=defaultdict(list)
    for i,j in combinations_with_replacement(modes,2):
        if k(i)+k(j):
            by[add(i,j)].append((i,j,1 if i==j else 2))
    reps=sorted({tuple(sorted(map(abs,x)))for x in by})
    cs=Counter();ds=Counter()
    entries=iter(map(F,g['entries']))
    pos=trace=0
    v0=F()
    for z in reps:
        P=by[z];t=k(z);q=t+m
        n=len(P);active=0<t<=81
        orbit_size=sum(tuple(sorted(map(abs,x)))==z for x in by)
        dim=n+active
        H=[[F()for _ in range(dim)]for _ in range(dim)]
        if active:H[-1][-1]=F(1)
        drift=[]
        for j,(u,v,b) in enumerate(P):
            drift.append((m+k(u))*(k(u)-t)/(q+m+m+k(u)+k(v))+
                         (m+k(v))*(k(v)-t)/(q+m+m+k(u)+k(v)))
            for i in range(j+1):
                H[i][j]=H[j][i]=next(entries)
            if active:H[j][-1]=H[-1][j]=next(entries)
        pos+=pivots(H)
        for j,(u,v,b) in enumerate(P):
            if active:
                gain=T*H[j][-1]+charge-F(k(u)+k(v)-t,2)+delta(t)*q*drift[j]/t
                cs[orbit([u,v,inv(z)])]+=orbit_size*b*t*gain
                if k(u)*k(v)==0:
                    assert gain==0 and drift[j]==-m*t/(2*q+m)
                    trace+=orbit_size
                v0+=orbit_size*2*b*delta(t)/w*(drift[j]/50)**2/((m+k(u))*(m+k(v)))
            for i,(a0,b0,c) in enumerate(P[:j+1]):
                term=T*T*H[i][j]-C*t/4
                if active:term+=delta(t)*lam/L*drift[j]*drift[i]
                ds[orbit([u,v,inv(a0),inv(b0)])]+=term*orbit_size*b*c*(1+(i!=j))
    assert next(entries,None) is None and trace==122 and pos==522
    assert len(by)==829 and len(reps)==39
    assert not any(cs.values()) and not any(ds.values())
    assert v0==F(json.loads((here.parent/'density_current/verified.json').read_bytes())['weighted_U'])
    return dict(cubic_orbits=len(cs),quartic_orbits=len(ds),pivots=pos,traces=trace)
def scalar():
    p=read('spline');f=read('form')
    assert F(p['lam'])==lam and F(p['w'])==w and F(p['center'])==Y and F(p['L'])==L
    assert p['shell']==0 and F(p['coef'])==0
    kappa,c,eta,b=[F(p[x])for x in ('kappa','corr','mu0','b')]
    cap=F(f['B_upper'])
    D=F(f['D']);disc=F(f['disc_lower'])
    R=F(p['radius']);n=p['n'];h=2*R/n
    a0,B=[[F(y,p['scale'])for y in p[k]]for k in ('a','B')]
    assert a0[0]==a0[-1]==B[0]==B[-1]==0 and len(a0)==len(B)==2*n+1
    r=m+kappa;H=eta/b-c*c
    assert min(b,H,L,D,cap,r,disc)>0
    S=T0=shift=trace=F();N=0
    rho=1-F(1,10**17)
    for v,j in Counter(k(x)for x in modes).items():
        q=m+v
        Z=(1-delta(v)/lam)*10**64
        t=F(isqrt(Z.numerator//Z.denominator),10**32)
        a1=lam*t*t
        assert 0<t<=1 and delta(v)<=lam-a1<=delta(v)/rho
        shift+=j*(lam*kappa-a1*((q+kappa)/t-q))/2
        trace-=j*delta(v)*(1-q*t/(v+r))*m*v/(25*(2*q+m))
        S+=j*t/(v+r)
        T0+=j*t*v/(v+r)
        M=[[1/(b*H),-c/H,F(),F()],[-c/H,eta/H,F(),F()],[F(),F(),L,F()],[F(),F(),F(),D/v if v else F()]]
        row=[r,F(v),F(v),F(int(v>0))]
        N0=[[M[i][l]-row[i]*row[l]/(v+r)**2 for l in range(4)]for i in range(4)]
        for d in range(1,5):
            for sub in combinations(range(4),d):
                assert a.det(N0,sub)>=0
                N+=1
    def base(x):
        y=x-Y
        f0=m*y*((m-1)*x-m*Y-x**3/6)+123*(x*x/2-(m-1))
        f0+=lam*kappa*(m*y*y-123)/2+lam*(kappa*y)**2/4+shift+(trace-8*T0/50)*y
        f1=m-1-x*x/2+(m+8)*y/50+lam*kappa/2+C*L*y*y/(2500*lam)+w/rho
        return f0,f1
    for sign in [-1,1]:
        for samples in zip(*(base(sign*(R+F(j,4)))for j in range(5))):
            assert max(a.interpolate(samples))<=0
    def sample(i,t):
        x=(i+t)*h-R;f0,f1=base(x)
        def cubic(z):
            p=(1-t)*z[2*i]+t*z[2*i+1]
            q=(1-t)*z[2*i+1]+t*z[2*i+2]
            return p*(1-t)+t*q,2*(q-p)/h
        v,d=cubic(a0);u,e=cubic(B)
        def cost(j):
            p,q=a0[2*i+j],B[2*i+j]
            return (p*p/b-2*c*p*q+eta*q*q)/H
        pen=(1-t)**2*cost(0)+2*t*(1-t)*cost(1)+t*t*cost(2)
        x0=f0+pen/lam+r*(S*d-(x-Y)*v)+T0*e
        return (cap-x0)/T0,f1-e
    for i in range(n):
        x,y=map(a.bernstein,zip(*(sample(i,F(j,4))for j in range(5))))
        for z,v in zip(x,y):
            assert 1-4*D*v/lam>=disc and (2*D*z>=lam or v<=z-D*z*z/lam)
    assert T0>0 and n*5==f['count']
    return dict(B=str(f['B_upper']),controls=n*5,principal_minors=N,half_lines=2)
def record(name,data):
    print(json.dumps(data,indent=1))
    path=here/(name+case+'.json')
    if '--write' in sys.argv:
        with path.open('x',encoding='ascii')as fp:
            json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==data
if __name__=='__main__':record('audit',dict(gram=tensor(),form=scalar()))
