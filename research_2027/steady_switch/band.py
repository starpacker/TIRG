"""Exact test for the frozen angular bands. Coordinates in 0.001 turns."""
import numpy as np
import csv

EDGE=np.array([0,360,450,560],dtype=np.int64)
def intervals(bits,s):
    assert (s%2==0)==bool(bits[0])
    q=np.r_[s,s+np.cumsum(bits[1:]!=bits[:-1])]
    u=lambda r:1000*(r//4)+EDGE[r%4]
    return u(q)-2,u(q+1)+2

def params(bits,s):
    L,U=intervals(bits,s)
    i=np.r_[0,1+np.flatnonzero(bits[1:]!=bits[:-1])]
    j=np.r_[i[1:]-1,len(L)-1]
    # Matrix axes earlier, later. Numerators in milliturns.
    d=j[None,:]-i[:,None]
    a=U[j][None,:]-L[i][:,None]
    t=i[None,:]-j[:,None]
    b=L[i][None,:]-U[j][:,None]
    if np.any((d>0)&(a<5*d)):return None
    if np.any((t>0)&(b>85*t)):return None
    if not np.any(d>0):return None
    # integer inputs <= 1200 samples. Distinct quotients differ by >=1/1200^2
    ad=np.divide(a,d,out=np.full(a.shape,1e9),where=d>0)
    bt=np.divide(b,t,out=np.full(b.shape,-1e9),where=t>0)
    ia=ad.argmin()
    ib=bt.argmax()
    A,E=int(a.flat[ia]),int(d.flat[ia])
    B,F=int(b.flat[ib]),int(t.flat[ib])
    if A>85*E:A,E=85,1
    if B<5*F:B,F=5,1
    return max(B*E,A*F),A*F

def initial(bits):
    return (0,2) if bits[0] else (1,3)

def opt(bits):
    ratios=[v for s in initial(bits) if (v:=params(bits,s)) is not None]
    if not ratios:return 0,0
    a,b=min(ratios,key=lambda v:v[0]/v[1])
    import math
    g=math.gcd(a,b)
    return a//g,b//g

def work(bits,T):
    # outer interval of discrete power (watts). T in N m, n-1 bins.
    values=[]
    z=np.arange(len(bits))
    for s in initial(bits):
        L,U=intervals(bits,s)
        L=np.maximum.accumulate(L-5*z)+5*z
        U=np.minimum.accumulate(U-85*z)+85*z
        L=np.maximum.accumulate((L-85*z)[::-1])[::-1]+85*z
        U=np.minimum.accumulate((U-5*z)[::-1])[::-1]+5*z
        if (L>U).any():continue
        w=np.r_[-T[0],-np.diff(T),T[-1]]*(2*np.pi*20/(1000*len(T)))
        values.append((np.minimum(w*L,w*U).sum(),np.maximum(w*L,w*U).sum()))
    return (min(a for a,b in values),max(b for a,b in values)) if values else None

def row(bits):
    return (*opt(bits),*opt(bits[::-1]))

if __name__=='__main__':
    a=np.load('input.npy')
    with open('band.csv','w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['id','f_num','f_den','b_num','b_den'])
        for i,x in enumerate(a[:,0]):w.writerow((i,*row(np.unpackbits(x))))
