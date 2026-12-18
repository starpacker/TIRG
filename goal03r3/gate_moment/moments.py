"""Fourth-moment domination under gamma_2 via Wiener chaos contractions."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from math import factorial
import numpy as np
from mpmath import iv
R=iv.mpf
iv.dps=48
def rr(f):
    f=F(f)
    return R(f.numerator)/f.denominator
def wick4(sig):
    # Coefficient of t^0 in a product of four probabilists' Hermites.
    # H_i H_j = sum_k k! C(i,k) C(j,k) H_{i+j-2k}.
    from math import comb
    c=[R(0)]*9
    for i,j in product(sig,repeat=2):
        for k in range(min(i,j)+1):
            c[i+j-2*k]+=sig[i]*sig[j]*factorial(k)*comb(i,k)*comb(j,k)
    return sum(t*t*factorial(j) for j,t in enumerate(c))
def endpoint(r):
    # r=25*a; the two endpoints have denominator 25.
    P=np.array([v for v in product(range(-3,4),repeat=3) if sum(a*a for a in v)<=9],np.int64)
    K=9*(P*P).sum(1)
    q=K+2
    assert len(P)==123 and q.max()==83 and q.min()==2
    dot=9*P@P.T
    g=F(r)
    den=g.denominator
    assert den<=25
    B=(dot*den+g.numerator)*(K[:,None]+K[None,:]+2*dot<=81)
    assert abs(B).max()<=2200
    d=sum((F(int(k))-g)/int(k+2) for k in K)-114+F('3.36')*g
    T=[sum(F(int(num)**2,int(v)*int(w)*den**2) for num,w in zip(row,q)) for row,v in zip(B,q)]
    mean=(d*d+2*sum(T))/10**7
    H=[8*t+4*d*(int(k)-g)/int(v) for k,v,t in zip(K,q,T)]
    sig2=sum(h*h for h in H)/(2*10**14)
    # Ordered quadruples with sum zero.
    groups=defaultdict(list)
    for i,j in product(range(len(P)),repeat=2):groups[tuple(P[i]+P[j])].append((i,j))
    tensor=0; count=0
    for n,L in groups.items():
        i,j=np.array(L).T[:,:,None]
        k,l=np.array(groups[tuple(-x for x in n)]).T[:,None,:]
        N=8*(B[i,j]*B[k,l]+B[i,k]*B[j,l]+B[i,l]*B[j,k])
        D=q[i]*q[j]*q[k]*q[l]
        assert abs(N).max()<=24*2200**2 and (N*N).min()>=0 and D.min()>=16
        tensor+=sum(map(int,((N*N+D-1)//D).ravel()))
        count+=D.size
    sig4=F(tensor,24*den**4*10**14)
    return mean,sig2,sig4,count
def shift(j):return R('2.28')/R('2.68')*(1-R('.99732')**j)
lower=F('1.48')
upper=F('2.28')
eps=F('0.0002')
extra=F(1,10**7)*(1+1/eps)*(F('.092')**3/F('.12'))**2
tau=F('.00035')
def checks():
    assert rr(lower)/25<shift(27) and shift(42)<rr(upper)/25<R('.092')
    assert 96*iv.exp(-R('13.5'))<R('.000132')
    second=fourth=R(0)
    for r in (lower,upper):
        m,v,w,n=endpoint(r)
        print('r, count, E, sd2, sd4, added shift',float(r),n,float(m),float(v)**.5,float(w)**.5,float(extra))
        a=rr(1+eps)
        z=abs(a*rr(m)+rr(extra)-rr(tau))
        second+=a*a*rr(v+w)+(a*rr(m)+rr(extra))**2
        fourth+=wick4({0:z,2:a*iv.sqrt(rr(v)/2),4:a*iv.sqrt(rr(w)/24)})
    factor=iv.exp(R('1.5'))/R('1.273')
    second*=factor
    fourth*=factor
    print('second and fourth upper',second.b,fourth.b)
    for b in (16,32,64,128,256,512):
        print('blocks and Laplace guards',b,*[float(iv.sqrt(27*x/(b*16384)).b) for x in (second,fourth)])
    return second.b,fourth.b
if __name__=='__main__':checks()
