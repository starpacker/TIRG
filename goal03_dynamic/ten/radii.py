"""Stationary Wasserstein p radii, with the sampling/numerical assumptions in PROOF.md."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial, exp, ceil
from hashlib import sha256
import json, os, sys
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
here=Path(__file__).resolve().parent
src=here.parents[1]/"goal03r21"/"static.npy"
assert sha256(src.read_bytes()).hexdigest()=="73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf"
X=np.load(src)
n=163840
assert X.shape==(n,19) and np.isfinite(X).all()
assert np.min(X[:,18])>.59801
kset=[0,3,8,20,64,800,4000,30000,80000]
qset=[3689,3570,3490,3368,3165,2480,1910,865,0]
pvals=(6,8,10,12,14)
lam=.12
def checks():
    def k0(b):
        t=1/(4*(F(1,6)-b))
        return t/10000+(t/200)**2/(F(1,2)-t/4)
    assert 81*(k0(F('.03'))-k0(F('.005')))<F('.119')
    assert F(27,256)*(F('.04058')*8)**4/F('.479')**3<F('.011')
    def atan(d,k):
        return sum(F((-1)**j,d**(2*j+1)*(2*j+1)) for j in range(k))
    norm=F('2.50662827')
    assert norm**2<2*(16*atan(5,20)-4*atan(239,5))
    for k,qq in zip(kset,qset):
        x=F(qq,1000)
        u=sum((-1)**j*x**(2*j+1)/(2**j*factorial(j)*(2*j+1)) for j in range(61))
        r=F(int((F(1,2)-u/norm)*10**12),10**12)
        assert 0<r<1 and n*r>k
        if k<=64:
            s=sum((n*r)**j/factorial(j) for j in range(k+1))
            a=r*(n-k)-18
            assert a>0 and s<sum(a**j/factorial(j) for j in range(221))
        else:
            assert (n*r-k)**2>36*n*r
    # include two prices in joint risk as documented
    assert 2*66*len(kset)*len(pvals)*1.524e-8<.000091
def statistic(t,p,far=False):
    Y=X+1.01e-6
    R=Y[:,7:13]@(t**np.arange(6,dtype=float))
    N=Y[:,13:16]@(t**np.arange(3,dtype=float))
    op=Y[:,6]+Y[:,14]*t+Y[:,15]*t*t
    C=N*N+(p-2)*op*op
    b=.03
    f=X[:,18]-1.01e-6-.119-.04058*t
    u=-1+.119*2.974+(.04058*2.974-.04)*t
    if not t:
        f=X[:,16]-1.01e-6
        u=0
        b=.005
    def cap(A,H):
        # sup z^((p-2)/2)(H-Az-bz^2), stably evaluated
        A=A-1e-9
        H=H*(1+1e-9)+1e-9
        D=np.sqrt((p*A)**2+4*(p-2)*(p+2)*b*H)
        z=2*(p-2)*H/(D+p*A)
        return z**(p//2-1)*(2*H+2*b*z*z)/(p*lam)*(1+1e-8)
    if far:
        return cap(-1-.011*84-lam-1.,C+21*R*R)
    assert np.min(f)>.15
    out=np.inf
    for frac in (.20,.425,.65,.875):
        d=frac*f
        out=np.minimum(out,cap((f-d)*2.974+u-lam,C+R*R/(4*d)))
    return out
def phi(x):
    return exp(-x*x/2)/2.50662826
def risk(x):
    return .5 if not x else min(.5,phi(x)/x)
def main():
    checks()
    table=dict(W={},terms={},k=kset,q_milli=qset,ranked={})
    for p in pvals:
        rows=[]
        for j in range(66):
            x=statistic(min(j,64)/8,p,j==65)
            assert np.min(x)>0 and np.isfinite(x).all()
            rows.append([float(y) for y in -np.partition(-x,kset)[kset]])
        table['ranked'][p]=rows
        # integrate upper survival staircase, using the least available risk
        pairs=[(z,risk(q/1000+j/8)) for j,row in enumerate(rows[:65]) for z,q in zip(row,qset)]
        base=rows[65][0]
        assert base>=max(z for z,_ in pairs)
        r=1.; last=0.; S=0.
        for z,u in sorted(pairs+[(base,1.)]):
            S+=r*(z-last)
            r=min(r,u)
            last=z
        a=2*p+4
        L=8+qset[0]/1000
        tail=base*a*phi(L)/(8*L*(L-(a-1)/8))
        table['terms'][p]=[S,tail]
        table['W'][p]=ceil(((S+tail)*1.000001)**(1/p)*10000)/10000
        print(p,table['W'][p],S,tail,flush=True,file=sys.stderr)
    print(json.dumps(table,indent=1))
if __name__=='__main__':
    main()
