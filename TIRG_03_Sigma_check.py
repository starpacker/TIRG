"""TIRG 03.Sigma, feasibility only. Requires Python >=3.10, NumPy.
Standalone: deterministic formal response, stencil, exact rational checks.
Optional argument: root of 331b66d for a read-only development-array replay.
No stochastic samples. Nothing in this file certifies the full 3D remainder.
"""
import sys, hashlib
from pathlib import Path
import numpy as np
from math import comb,factorial
if not __debug__:
    raise RuntimeError('Run without -O.')
import itertools as it
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
import math
p=((1,0),(1,2),(-1,-1),(-1,-1))
def neg(z):return tuple(-i for i in z)
def summ(z):return tuple(map(sum,zip(*z)))
def dot(u,v):return sum(a*b for a,b in zip(u,v))
modes=sorted({summ(c) for i in range(1,4) for c in it.combinations(p,i)})
def kernel(mass='2.670105867352688',mean='.824',drive='.02',mode=0):
    # Extract order two in a formal multiplier of the whole quadratic force.
    # At this order the connected four-leg trees use only subset momenta.
    m,beta,g=map(Q,[mass,mean,drive])
    q={a:m+9*dot(a,a) for a in modes}
    @lru_cache(None)
    def rate(z):return sum((q[i] for i in z),Q(0))
    @lru_cache(None)
    def trans(z,order):
        moves=defaultdict(Q)
        for i,j in it.combinations(range(len(z)),2):
            if z[i]==neg(z[j]):
                moves[z[:i]+z[i+1:j]+z[j+1:],order]+=2
        if order:
            for k,x in enumerate(z):
                for a in modes:
                    b=summ([x,neg(a)])
                    if b in q:
                        moves[tuple(sorted(z[:k]+z[k+1:]+(a,b))),order-1]+=-9*g*dot(a,b)-beta/2
        return {k:v for k,v in moves.items() if v}
    @lru_cache(None)
    def stat(z,n):
        if not z:return Q(int(n==0))
        if sum(x for x,y in z) or sum(y for x,y in z):return Q(0)
        return sum((w*stat(*k) for k,w in trans(z,n).items()),Q(0))/rate(z)
    # Backward in time, first propagate late, then multiply by F and
    # propagate the earlier lag. Dictionary keys are exact decay rates.
    def side(left,F,late):
        @lru_cache(None)
        def step(z,n,l):
            out=defaultdict(Q)
            base=rate(z)
            if l:
                out[base,0]+=stat(tuple(sorted(left+z)),n)
            else:
                for (a,_),v in step(tuple(sorted(F+z)),n,1).items():
                    out[a,base]+=v
            for (zn,nn),coef in trans(z,n).items():
                for (a,b),v in step(zn,nn,l).items():
                    c=a if l else b
                    assert base!=c
                    s=coef*v/(base-c)
                    out[a,b]+=s
                    out[(base,b) if l else (a,base)]-=s
            return {k:v for k,v in out.items() if v}
        return step(late,2,0)
    raw=defaultdict(Q)
    for a,b,c in [(1,2,1),(0,2,-1),(0,1,1)]:
        for i,j,sgn in [(a,b,1),(b,a,-1)]:
            groups=tuple(tuple(sorted(vec for vec,frame in zip(p,(i,1,j,mode)) if frame==f)) for f in range(3))
            if not groups[0] or not groups[2]: continue
            for (x,y),v in side(*groups).items():
                raw[x,y]+=sgn*c*x*y*v
    out=defaultdict(Q)
    for (x,y),v in raw.items():
        out[x,y]+=v/2
        out[y,x]+=v/2
    out={k:w for k,w in out.items() if w}
    atzero=-36*g*stat(tuple(sorted([summ([p[0],p[2]]),p[1],p[3]])),1)
    assert sum(out.values())==atzero,(sum(out.values()),atzero)
    return out
def mix(m,b,weight):
 out=defaultdict(Q)
 for k,w in enumerate((weight/2,1-weight,weight/2)):
  if w==0:continue
  for r,v in kernel(m,b,mode=k).items():
   out[r]+=w*v
 return {r:v for r,v in out.items() if v}
@lru_cache(None)
def basis(z,n):
 # outward interval via exact fixed-point flooring
 z=z*Q(3,250)
 delta=z**(n+1)/factorial(n+1)
 coeff=[(-z)**j/(factorial(j)*comb(n,j)) for j in range(n+1)]
 d=10**14
 v=[int(sum(comb(i,j)*coeff[j] for j in range(i+1))*d//1) for i in range(n+1)]
 return v,delta+Q(1,d)
def upper(K,a,b,n=16):
 d=10**14
 B=[[0]*(n+1) for _ in range(n+1)]
 err=Q(0)
 for (x,y),v in K.items():
  U,eu=basis(x,n); V,ev=basis(y,n)
  f=v*x**a*y**b
  t=(f*d)//1
  err+=abs(f)*(eu+ev+eu*ev)+Q(1,d)*(1+eu)*(1+ev)
  for i,ii in enumerate(U):
   for j,jj in enumerate(V):
    B[i][j]+=t*ii*jj
 return Q(max(map(max,B)),d**3)+err, Q(min(map(min,B)),d**3)-err

H=Q(1,250)
RHO=Q(1,3)
# Each term (lags in units of H, integer weight) acts on D/(a*b).
ROWS=((1,1,6),(1,2,-4),(2,1,-4),(1,3,1),(3,1,1),(2,2,1))
def weights(rho=RHO):
    w=defaultdict(Q)
    # Reversal enforced explicitly, and the interchangeable -b legs averaged.
    for a,b,d in ROWS:
        for m in range(a,5-b):
            for f,g in [(m-a,rho/2),(m,1-rho),(m+b,rho/2)]:
                for v,t,e in [(m,m+b,1),(m-a,m+b,-1),(m-a,m,1)]:
                    for i,j,sgn in ((v,t,1),(t,v,-1)):
                        for key in [(i,m,j,f),(i,m,f,j)]:
                            rev=tuple(4-x for x in key)
                            y=Q(d*sgn*e,4*a*b*(5-a-b))*g
                            w[key]+=y
                            w[rev]-=y
    assert all(w[k]==-w[tuple(4-x for x in k)] for k in w)
    assert all(w[k]==w[k[:2]+k[2:][::-1]] for k in w)
    return {k:v for k,v in w.items() if v}
def flatten(w):
    return np.array([float(w.get(k,0)) for k in it.product(range(5),repeat=4)])
def direct_stencil(w):
    # Evaluate the observable literally and as a tensor on deterministic test data.
    for r in range(1,6):
        x=np.arange(1.,16.).reshape(3,5)
        a,c,b=np.exp((.029+.311j)*r*x)
        total=0.
        for u,v,k in ROWS:
            for m in range(u,5-v):
                i,j=m-u,m+v
                wedge=(a[m]-a[i])*(b[j]-b[m])-(b[m]-b[i])*(a[j]-a[m])
                total+=k*(wedge*c[m]*(b[i]+4*b[m]+b[j])).real/(6*u*v*(5-u-v))
        y=sum(float(f)*(a[i]*c[j]*b[k]*b[l]).real for (i,j,k,l),f in w.items())
        assert abs(total-y)<1.e-10
def old_counterexample():
    h=float(H)
    t=42*h
    def ik(x):
        a=math.exp(-t*x)
        k=(1-(1+t*x)*a)/t**2
        return x*a+2*t*k,k
    mat=np.array([ik(1),ik(2)]).T
    c=np.linalg.solve(mat,[0,1])
    f=lambda u:-2.2e-5*math.exp(-u)*math.sin(u)
    u=c@np.array([f(h),f(2*h)])/h**2
    print('q=42 linear response, OU curvature, filtered', c@[1,2]/h,4.4e-5,u)
    assert -1.17e-4<u<-1.16e-4
def checks():
    for i in range(4):
        for j in range(4-i):
            value=sum(Q(w*a**i*b**j,(i+1)*(j+1)) for a,b,w in ROWS)
            exact=Q(i==j==0)
            if i+j==3:exact=Q(factorial(i)*factorial(j),4 if i*j==0 else 6)
            assert value==exact
    w=weights()
    direct_stencil(w)
    l1=sum(map(abs,w.values()))
    assert len(w)==172 and l1==Q(475,12)
    assert sum(a*a for a in w.values())==Q(3341,192)
    # Radial bound from goal03r16/spacing.md; three shell sizes, signed legs counted.
    rr=127*123/Q('.16')**2
    for n,c in zip([6,12,24],['3.31','3.04','2.79']):
        assert (Q(c)-Q('.0472'))**8>rr/(8*n)
    assert Q('.0472')**8>24*Q('.001')**4
    assert l1*Q('3.31')*Q('3.04')**2*Q('2.79')<3400
    print('weight count, l1, Peano constant, price threshold',len(w),l1,Q(5,6),Q('.0000054')/H**3)
    old_counterexample()

def spectral_price(v):
    # Exact closure through the coefficient of the second power of the
    # quadratic vertex. Symmetry of the two lag orders is built in.
    assert all(v.get((b,a))==z for (a,b),z in v.items())
    assert all(a>0 and b>0 for a,b in v)
    def at(a,b):
        x,y=float(H*a),float(H*b)
        l,r=-math.expm1(-x),-math.expm1(-y)
        return l/x*r/y*(1+(l+r)/2+(l*l+r*r)/3+l*r/4)
    return math.fsum(float(z)*at(a,b) for (a,b),z in v.items())

def transfer_interval(v):
    # Exact rational enclosures for the *calibration* at the physical spacing.
    @lru_cache(None)
    def lag(x):
        z=x*H
        assert 0<z<1
        a=sum((-z)**i/factorial(i) for i in range(19))
        return 1-a,1-a+z**19/factorial(19)
    def endpoint(x,y,k):
        a,b=lag(x)[k],lag(y)[k]
        return a*b/(x*y*H**2)*(1+(a+b)/2+(a*a+b*b)/3+a*b/4)
    return [sum(c*endpoint(x,y,k if c>=0 else 1-k) for (x,y),c in v.items()) for k in [0,1]]

def direct(m,beta):
    # An independent ordered time integral. Three-point moments have one
    # vertex. Four-point moments have two. The external legs have no
    # opposite pair. There is no Gaussian disconnected four-point term.
    q=lambda k:m+9*dot(k,k)
    vertex=lambda a,b:-.18*dot(a,b)-beta/2
    def bridge(a,x,b,y,c,z):
        # Integral over s<=x, with a the later outgoing vertex.
        nodes=sorted({x,min(x,y),min(x,z)})
        qa,qb,qc=q(a),q(b),q(c)
        def f(s):
            return math.exp(-qa*(x-s)-qb*abs(y-s)-qc*abs(z-s))/(qb*qc)
        ans=f(nodes[0])/(qa+qb+qc)
        for l,r in zip(nodes,nodes[1:]):
            rate=qa+(qb if y>=r else -qb)+(qc if z>=r else -qc)
            ans+=f(l)*(math.expm1(rate*(r-l))/rate if rate else r-l)
        return ans
    @lru_cache(None)
    def src(i,t):
        total=0.
        for j in range(4):
            if i==j:continue
            k,l=[u for u in range(4) if u!=i and u!=j]
            a,b,c=summ([p[i],p[j]]),p[k],p[l]
            x,y,z=t[i],t[k],t[l]
            third=2*(vertex(b,c)*bridge(a,x,b,y,c,z)
                     +vertex(a,c)*bridge(b,y,a,x,c,z)
                     +vertex(a,b)*bridge(c,z,a,x,b,y))
            total+=2*vertex(neg(p[j]),a)*math.exp(-q(p[j])*abs(t[i]-t[j]))/q(p[j])*third
        return total
    nodes,wt=np.polynomial.legendre.leggauss(9)
    t0=(0.,)*4
    init=sum(src(i,t0) for i in range(4))/sum(map(q,p))
    def ordinate(indices):
        t=tuple(float(H)*r for r in indices)
        ts=sorted(set(t))
        y=init*math.exp(-sum(q(k)*(u-ts[0]) for k,u in zip(p,t)))
        for l,r in zip(ts,ts[1:]):
            late=[i for i in range(4) if t[i]>=r]
            for n,w in zip(nodes,wt):
                s=float((r+l+(r-l)*n)/2)
                u=tuple(min(j,s) for j in t)
                e=math.exp(-sum(q(p[i])*(t[i]-s) for i in late))
                y+=float(w)*(r-l)*e*sum(src(i,u) for i in late)/2
        return y
    return math.fsum(float(w)*ordinate(i) for i,w in weights().items())

def reference():
    error=[]
    for m in ['1','2.670105867352688','2.974','3']:
        # Passive two-vertex coefficient cancels identically after symmetrization.
        passive=defaultdict(Q)
        for mode,w in enumerate([Q(1,6),Q(2,3),Q(1,6)]):
            for pair,x in kernel(m,'.824','0',mode).items():passive[pair]+=w*x
        assert all(x==0 for x in passive.values())
        for b in ['0','.654','.824','.996']:
            v=mix(m,b,RHO)
            leading=sum(v.values())
            z=spectral_price(v)
            obs=z*float(H**2)
            raw=direct(float(m),float(b))
            error.append(abs(obs-raw))
            print('OU coefficient',m,b,'K00=%.9g finite=%.9g raw=%.9g'%(float(leading),z,obs))
            assert (z>0)==(b!='0')
            if b=='0':continue
            p,q=upper(v,3,0)[0],upper(v,2,1)[0]
            assert p/2+q/3 < 0
            if (m,b)==('2.974','.824'):
                lo,hi=transfer_interval(v)
                assert Q('.0000008093')<lo-leading<=hi-leading<Q('.0000008094')
                sep=sum(abs(c)*(x**3/2+x*x*y/3) for (x,y),c in v.items())
                print('reference only: signed Bernstein U30,U21,weighted and separate',*map(float,[p,q,p/2+q/3,sep]))
                assert sep>Q('84.375')
    print('max abs difference of two formal-response calculations',max(error))
    assert max(error)<1e-18
def archived(root):
    paths={
     'goal03r6/channels.npy':'fdcf79860fa3b6191095b532554aab1e92befcdd202960c9d0124df1ed644321',
     'goal03r6/flux.npy':'d6eb5317d230e40e6d4f8edd3ac4fb000497adaa7c4eba84b7978878c9d17076',
     'goal03r6/joint0.npy':'2ba8b6913d61541cdb8c4c28732a00232b9f73dcd3acc507603f3e7025acaa86',
     'goal03r6/joint1.npy':'5d5117cd9dddce8dc619746b2c71fcda4e8b6615c23c90058f3ac990a7024650',
     'goal03r6/uncontracted.npy':'f60448c14c3e4b6c666714f547d879a39fa13686c6affaa3609341e34c76f913',
     'goal03r7/b2.npz':'728ff5ae5d52a21501bae9be8aed689c960cee35c540a9efc5d69f4f17a64aca',
     'goal03r7/stencil.npz':'a1785552040a7365bb87055bd0bca1fc6e2bb10aedaf3e8c478569637c08935d'}
    for file,digest in paths.items():
        assert hashlib.sha256((root/file).read_bytes()).hexdigest()==digest,file
    def get(k):
        return np.load(root/'goal03r6'/(k+'.npy'),allow_pickle=False)
    bank=np.stack([get('joint0')[:,:2].sum(1),get('joint1')[:,:2].sum(1),
                   get('flux').sum(1)/2,(get('channels').sum(0)+get('uncontracted').sum(0))/2],axis=1)
    with np.load(root/'goal03r7/b2.npz',allow_pickle=False) as t:
        approx=-.72*float(H**2)*t['triad'][2]
    with np.load(root/'goal03r7/stencil.npz',allow_pickle=False) as t:
        w=t['hidden'].reshape((5,)*4)
        old=((w+w.swapaxes(2,3))/2).ravel()
    def diag(w,label):
        z=np.einsum('i,ijk->jk',w,bank)
        y=z[:,1:]-z[:,0:1]
        print(label,'passive, paired5, paired6 in 1e-10; apparent loss in 1e-6 (not a bound)')
        print(np.round(np.c_[z[:,0]*1e10,y*1e10,(approx-y[:,1])*1e6/float(H**2)],5))
        return y
    test=diag(old,'03R.7 control')
    assert np.allclose(test[:,1]*1e10,[4.51056,11.51590,12.61236,6.22723],rtol=0,atol=.00002)
    for r in [Q(0),Q('0.30'),RHO,Q('0.40')]:
        w=flatten(weights(r))
        y=diag(w,'rho='+str(r))
        assert (y>0).all()
        if r==RHO:
            assert 6.11<1e10*y.min()<6.12 and 9.78<1e10*y.max()<9.79
            assert (approx-y[:,1]).max()<5.4e-6*float(H**2)
    print('Seven archive hashes and development projections checked.')
if __name__=='__main__':
    checks()
    reference()
    if len(sys.argv)>1:archived(Path(sys.argv[1]))
    else:print('No repository path supplied. Development-array replay skipped.')
    print('Calibration only. Actual interacting remainder OPEN. Gate D NOT PASSED.')
