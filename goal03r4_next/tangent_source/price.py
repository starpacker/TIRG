"""Visible Gaussian source. Unconditional only when explicit static assumptions
are themselves proved. No physical updates or new probability events here.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import factorial,comb
import sys,os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'memory_response'))
from contrast import knots
B=F('.55')/32
S=10**21
LEVELS=(2,4,6,8,10)
def up(x):
    x=F(x)
    return F(-(-x.numerator*S//x.denominator),S)
def rootint(v,k):
    # Least nonnegative integer whose k-th power is >= v.
    assert v>=0 and k>=1
    if v<2 or k==1:return v
    x=1<<((v.bit_length()+k-1)//k)
    while True:
        y=((k-1)*x+v//x**(k-1))//k
        if y>=x:break
        x=y
    if x**k<v:x+=1
    assert (x-1)**k<v<=x**k
    return x
def rt(t,k=2):
    t=F(t)
    assert t>=0
    return F(rootint(-(-t.numerator*S**k//t.denominator),k),S)
def cov(m,s,x,y):
    # E[A]<=m, sd(A)<=s, E[X]<=x, E[X²]<=y for A,X>=0
    if x*x*(m*m+s*s)<=y*m*m:return up(m*x+s*rt(y-x*x))
    return rt(y*(m*m+s*s))
def y0(e2,o2,e4,e2o2,o4,more=None):
    z={2:list(map(F,[e2,o2])),4:list(map(F,[e4,e2o2,o4]))}
    z[10]=[up(F('2.559')**10/comb(10,2*j)) for j in range(6)]
    # Interpolate even mixed initial moments componentwise. First interpolate
    # between adjacent even exponents if the desired relative power is fractional.
    for n in (6,8):
        z[n]=[]
        for j in range(n//2+1):
            rows=[]
            for i in range(3):
                a=6*j-(10-n)*i
                if not 0<=a<=5*(n-4):continue
                k,r=divmod(a,n-4)
                value=z[4][i]**(10-n)*z[10][k]**(n-4-r)
                if r:value*=z[10][k+1]**r
                rows.append(rt(value,6))
            z[n].append(min(rows))
    if more:
        for n,w in more.items():
            assert len(w)==n//2+1
            z[n]=[min(x,F(y)) for x,y in zip(z[n],w)]
    return z
@lru_cache(None)
def grid():
    q=knots()
    assert q[0]==(0,1) and q[-1][0]>32*B
    return tuple(((min(b,32*B)-a)/32,p) for (a,p),(b,_) in zip(q,q[1:]) if a<32*B)
@lru_cache(None)
def ramps(n,k):
    # Precompute index for the layer cake of min(M,c P(gamma > t)^a).
    x,y,rows=F(0),F(0),[]
    for width,p in grid():
        a=rt(p**(k-n),k)
        rows.append((a,x,y))
        x+=width
        y+=width*a
    assert x==B and all(v[0]>=w[0] for v,w in zip(rows,rows[1:]))
    return tuple((a,x,y0) for a,x,w in rows+[(F(0),x,y)] for y0 in [y-w])
def boundline(n,k,M,c):
    rows=ramps(n,k)
    i,l=0,len(rows)-1
    while i<l:
        j=(i+l)//2
        if rows[j][0]*c<=M:l=j
        else:i=j+1
    _,s,t=rows[i]
    return up(s*M+t*c)
def charge(z,n,j):
    M=z[n][j]
    out=B*M
    for k in LEVELS:
        if k<=n:continue
        a,h=divmod(j*k,n)
        value=z[k][a]**(n-h)
        if h:value*=z[k][a+1]**h
        out=min(out,boundline(n,k,M,rt(value,k)))
    if 2*n in z:
        out=min(out,cov(F('.113344')/32,F('.000982446'),M,z[2*n][2*j]))
    return up(out)
@lru_cache(None)
def transition(n):
    size=n//2+1
    A=[[0]*size for _ in range(size)]
    for i,row in enumerate(A):
        b=2*i;a=n-b
        row[i]=a*b
        if i:row[i-1]=comb(b,2)
        if i<size-1:row[i+1]=comb(a,2)
    N=comb(n,2)
    assert all(sum(row)==N for row in A)
    # Upward rational evaluation of (exp(B A)-I)/B.
    M=A
    ans=[[F(0)]*size for _ in range(size)]
    for p in range(1,25):
        for i in range(size):
            for j in range(size):ans[i][j]+=M[i][j]*B**(p-1)/factorial(p)
        M=[[sum(u*v for u,v in zip(row,col)) for col in zip(*A)] for row in M]
    excess=(B*N)**25/factorial(25)/(1-B*N/26)/B
    return [[up(a+excess) for a in row] for row in ans]
def advance(z):
    v={}
    for n in LEVELS:
        price=[charge(z,n,j) for j in range(n//2+1)]
        v[n]=[up(m+sum(k*x for k,x in zip(row,price))) for m,row in zip(z[n],transition(n))]
    return v
def visible(z,mean,sd):
    # q<=6 gamma/7 from the six nonconstant modes and |f_k|<=f_0.
    # Average the square over the orbit before bounding it by 12 qbar².
    qmax=6*B/7
    m2=mean**2+sd**2
    odd=cov(mean,sd,z[2][1],z[4][2])
    even=cov(12*m2,qmax*rt(m2),z[2][0],z[4][0])
    even=min(even,qmax*cov(mean,sd,z[2][0],z[4][0]))
    return up(even/(2*(1-qmax*qmax/12))),up(odd/(1-qmax*qmax/6))
def price(e2,o2,e4,e2o2,o4,q,sd,more=None,verbose=True):
    z=y0(e2,o2,e4,e2o2,o4,more)
    parts=[]
    if verbose:
        print('assumed moments e2 o2 e4 e2o2 o4 qbar sd(qbar)',e2,o2,e4,e2o2,o4,q,sd)
        for n in LEVELS:print('initial',n,*map(float,z[n]))
        print('i, e²,o²,e4,e²o²,o4, even,odd')
    for i in range(16):
        v=visible(z,F(q),F(sd))
        if verbose:print(i,*map(float,z[2]+z[4]+list(v)))
        parts.append(v)
        z=advance(z)
    total=up(sum(sum(v) for v in parts))
    if verbose:
        print('sum even, odd, total, mean per step, RMS',
              *map(float,[*map(sum,zip(*parts)),total,total/16,rt(total)]))
        print('exact rational upper',total)
    return total
def test():
    print('SCREEN ONLY. Seven entries assumed, with old gamma and L10 prices.')
    t=price('1.005','.032','1.01','.036','.0036','.00011','.000047')
    assert t<16*F('.000018')
if __name__=='__main__':
    assert __debug__
    test()
