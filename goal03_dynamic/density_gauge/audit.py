"""Independent exact verifier. Uses five-point interpolation and no square roots."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product,permutations,combinations
from math import comb
import json
home=Path(__file__).resolve().parent
assert __debug__
def read(tag):return json.loads((home/(tag+'.json')).read_bytes())
def det(A,ind):
    z=F()
    for s in permutations(ind):
        parity=sum(b>a for j,a in enumerate(s) for b in s[:j])
        term=F((-1)**parity)
        for i,j in zip(ind,s):term*=A[i][j]
        z+=term
    return z
def interpolate(y):
    # Return ordinary coefficients on the unit interval, by Newton differences.
    a=list(y);out=[F()]*5;basis=[F(1)]
    for k in range(5):
        for i,b in enumerate(basis):out[i]+=a[0]*b
        a=[v-u for u,v in zip(a,a[1:])]
        basis=[(4*u-k*v)/(k+1) for u,v in zip([F()]+basis,basis+[F()])]
    return out
def bernstein(y):
    powers=interpolate(y)
    return [sum(powers[i]*F(comb(t,i),comb(4,i)) for i in range(t+1)) for t in range(5)]
def verify(tag,out):
    p=read(tag);cert=read(out)
    cap=F(cert['I_upper'])
    c=F(p.get('corr',0))
    eta=F(p.get('mu0',1))
    R=F(p['radius']);n=p['n'];h=2*R/n
    a,w=[[F(y,p['scale']) for y in p[k]] for k in ('a','B')]
    assert a[0]==a[-1]==w[0]==w[-1]==0 and len(a)==len(w)==2*n+1
    m=F('2.974')
    beta=F('.824')
    K=[9*sum(x*x for x in j) for j in product(range(-3,4),repeat=3) if sum(x*x for x in j)<=9]
    lam,kappa,b,L,z=[F(p[key]) for key in ['lam','kappa','b','L','center']]
    r=m+kappa
    S=sum(1/(r+k) for k in K)
    T=sum(k/(r+k) for k in K)
    assert T==123-r*S and r>0 and 0<lam<2 and T>0 and cap>0
    D=F(cert['D'])
    H=eta/b-c*c
    assert min(b,H,L,D)>0
    N=0
    for q in sorted(set(K)):
        U=[[1/(b*H),-c/H,F(),F()],[-c/H,eta/H,F(),F()],
           [F(),F(),L,F()],[F(),F(),F(),D/q if q else F()]]
        v=[r,F(q),F(q),F(int(q>0))]
        Z=[[U[i][j]-v[i]*v[j]/(r+q)**2 for j in range(4)] for i in range(4)]
        for j in range(1,5):
            for idx in combinations(range(4),j):
                assert det(Z,idx)>=0
                N+=1
    def eval_base(x):
        y=x-beta
        base=m*y*((m-1)*x-m*beta-x**3/6)+123*(x**2/2-(m-1))
        base+=lam*kappa/2*(m*y*y-123)+lam*kappa*kappa*y*y/4
        v=(m-1)-x**2/2+m*y/50+lam*kappa/2+33*L*(x-z)**2/(2500*lam)
        return base,v
    for sign in [-1,1]:
        for t in zip(*(eval_base(sign*(R+F(j,4))) for j in range(5))):
            assert max(interpolate(t))<=0
    F0=F(cert['disc_lower'])
    assert F0>0
    for i in range(n):
        def sample(t):
            x=-R+(i+t)*h
            y=x-beta
            base,v=eval_base(x)
            def scalar(u):
                z1=(1-t)*u[2*i]+t*u[2*i+1]
                z2=(1-t)*u[2*i+1]+t*u[2*i+2]
                return (1-t)*z1+t*z2,2*(z2-z1)/h
            A,A1=scalar(a);B,B1=scalar(w)
            def energy(j):
                X,W=a[2*i+j],w[2*i+j]
                return (X**2/b-2*c*X*W+eta*W**2)/H
            pen=(1-t)**2*energy(0)+2*t*(1-t)*energy(1)+t*t*energy(2)
            H0=base+pen/lam+r*(S*A1-y*A)+T*B1
            return ((2-lam)*cap-H0)/T,v-B1
        left,right=map(bernstein,zip(*(sample(F(j,4)) for j in range(5))))
        for a0,b0 in zip(left,right):
            assert 1-4*D*b0/lam>=F0
            assert 2*D*a0>=lam or b0<=a0-D*a0**2/lam
    assert cert['count']==5*n
    return dict(cap=str(cap),principal_minors=N,cells=n,coefficients=5*n,tails=2)
if __name__=='__main__':
    print(json.dumps(dict(first=verify('first','initial'),main=verify('candidate','checked')),indent=1))
