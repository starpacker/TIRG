"""One-sided Wick tests and finite-time projected-information prices."""
from fractions import Fraction as F
from math import comb, factorial as fact, prod,lcm
import hashlib,sys,csv
from pathlib import Path
import os
for name in ('MKL_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name]='1'
from mpmath import iv
import numpy as np
iv.dps=40
R=iv.mpf
exp,sqrt=iv.exp,iv.sqrt
base=Path(__file__).resolve().parent
N=2**21
def chk():
    for row in (base/'freeze.sha256').read_text('ascii').splitlines():
        sha,f=row.split()
        assert hashlib.sha256((base/f).read_bytes()).hexdigest()==sha
def ratios(verbose=True):
    def wick(n):
        values=range(n%2,n+1,2)
        return sum(F((comb(i,r)*comb(j,r)*fact(r))**2*fact(i+j-2*r),fact(i)*fact(j))
            for i in values for j in values for r in range(min(i,j)+1))
    assert wick(4)==765 and wick(5)==5607
    assert (5670-765)*(5670-5607)>(3*sqrt(R(765)*5607)-5670)**2
    from itertools import product
    wave=[(x,y,z) for x,y,z in product(range(-3,4),repeat=3) if x*x+y*y+z*z<=9]
    Q=[5*9*sum(t*t for t in p)+8 for p in wave]
    Z=R('1.273945')*sqrt(R(prod(Q))/prod(n+2 for n in Q))
    assert Z>R('.60')
    den=lcm(*Q,5000000)
    mu={p:den*5//k+k*den//5000000 for p,k in zip(wave,Q)}
    # Zero Fourier coefficients of powers 2r of Cov(Y).
    terms=[R(1)]
    y={(0,0,0):1}
    for _ in range(5):
        out={}
        for (i,j,k),v in y.items():
            for (a,b,c),s in mu.items():
                key=(i+a,j+b,k+c)
                out[key]=out.get(key,0)+v*s
        y=out
        terms.append(R(sum(t*t for t in y.values()))/den**(2*len(terms)))
    T=R(sum(mu.values()))/den
    S=sum(comb(10,2*j)**2*fact(2*j)*prod(range(9-2*j,0,-2))**2*T**(10-2*j)*terms[j] for j in range(6))
    assert sqrt(sqrt(S))/12000<R('.108')
    # On t<=6.
    for j in range(1200):
        x,y=R(j+1)/200,R(j)/200
        v0=R('.0005')*(R('.187')*x**6-R('.2')*y**4+R('.36')*x**2)
        v=(sqrt(v0)+sqrt(R('.0005'))*R('3.31')*x**2)**2
        lw=R('.3')*x*x-y**4/24
        assert v<24 and exp(lw+v)<2 and exp(lw+v0)<R('1.8')
    assert exp(R('.3')*36-54)/Z<R('3e-19')
    assert 14*exp(-11)<R('.000234')
    if verbose:print('Z lower, J7 L4 upper',Z.a,(sqrt(sqrt(S))/12000).b)
    return Z
def data(verbose=True):
    chk()
    total=np.zeros(14,dtype=object)
    avg=np.zeros(20)
    peak=np.zeros(20)
    for j in range(256):
        with np.load(base/'parts'/('v%03d.npz'%j)) as z:
            assert int(z['part'])==j
            total+=z['upper'].astype(object)
            avg+=z['avg']/256
            peak=np.maximum(peak,z['maxima'])
    if verbose:print('diagnostic',avg,'max',peak)
    return [R(int(t))/(2**28*N) for t in total]
def price(x,Z,verbose=True):
    err=sqrt(R(22)/N)
    C=[765,765,765,5670,5670,765,5607,5607,0,0,0,0,0,765]
    y=[v/(1-err*sqrt(R(c))) for c,v in zip(C,x)]
    # Uncentered second-moment bounds for the remaining tests.
    D2=(x[8]+err*R('1.72')*sqrt(y[0]))/Z
    sd=sqrt(R('1.72')*y[1]/Z)
    D4=min(R('1.72')*y[0]/Z,1+2*sd+sd**2)
    X=x[9]+2*err*sqrt(sum(C[k]*y[k]**2 for k in (3,4,5)))
    Y=x[10]+R('1.8')*err*sqrt(C[6])*y[6]
    t=sqrt(2)*err/2
    nu=(t+sqrt(t*t+x[11]))**2
    lower=(-x[12]-R(11)/N)/R('.003')-R('.0015')*R('1.72')**2*(y[5]+y[13])
    # Seventh-order analytic price using the full Gaussian vector fourth moment.
    j7=R('.108')
    dr7=sqrt(2*sqrt(y[2]))*j7
    c7=2*sqrt(R('1.8')*min(sqrt(y[0])*j7**2,y[7]+sqrt(y[1])*j7**2))
    high=sqrt(X)+dr7
    sigma=high/sqrt(Z)
    omega=(sqrt(Y)+c7)/sqrt(Z)+R('.002')
    mean=R('.92')+(min(R(0),lower)-sqrt(nu)*high)/Z-R('1.e-6')
    # E_pi ||D||^(2k), k=3,4.
    A4=1+sqrt(sqrt(R(765)))*sqrt(y[1])
    D8=R('1.72')*A4**4/Z
    D6=sqrt(D4*D8)
    bad=R('1e-14')+R('3e-19')
    sixth=(15*D6+R('1e-18'))**(R(1)/6)
    gain=R('1.15')*bad**(R(1)/3)*sixth/sqrt(R('.0005'))
    # A pre-hit full step is substituted only if ||X||_4<=6.
    fee=gain*(1+exp(R('.0005')*(R('3.31')*36)**2/10))
    if verbose:
        print('second bounds',*[float(t.b) for t in y])
        print('mu, norm, sd, 4th, 6th, 8th',' '.join(str(float(v.b)) for v in (mean,D2,sd,D4,D6,D8)))
        print('nu, X, Y, dr7, c7, sigma, omega, fee',*[float(v.b) for v in (nu,X,Y,dr7,c7,sigma,omega,fee)])
    return mean-fee,sigma,omega,D2,sd,D4,D6,D8
if __name__=='__main__':
    Z=ratios()
    if '--checks' not in sys.argv: price(data(),Z)
