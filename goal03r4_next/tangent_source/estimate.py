"""Diagnostic only. Numerics for shell averaging and conditional moments."""
from pathlib import Path
import sys, math, functools
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'memory_response'))
from contrast import knots
import numpy as np
from scipy.linalg import expm
def gen(n):
    m=n//2+1
    T=np.zeros((m,m))
    for j in range(m):
        l=2*j;k=n-l
        T[j,j]=l*k
        if j:T[j,j-1]=l*(l-1)/2
        if j<m-1:T[j,j+1]=k*(k-1)/2
    return T
B=.55/32
moments={2:[1.005,.032],4:[1.01,.036,.0036],
    6:[1.05,.041,.0045,.0008],8:[1.10,.048,.0056,.001,.00031],
    10:[1.20,.058,.007,.00135,.00035,.00012]}
@functools.lru_cache()
def grid():
    pp=[];x=[]
    for d,p in knots():
        x.append(float(d)/32);pp.append(float(p))
        if x[-1]>=B:break
    x[-1]=B
    return np.array(x),np.array(pp[:-1])
def cov(m,t,w,z):
    # m E[X] + t sqrt(E[X²]-E[X]²) maximized on the feasible mean.
    h=np.minimum(w,m*np.sqrt(z)/np.hypot(m,t))
    return m*h+t*np.sqrt(np.maximum(z-h*h,0))
def run(moment=moments,q=1.1e-4,sd=4.7e-5,top=8,verbose=False,chord=False):
    x,p=grid()
    levels=list(range(2,top+1,2))
    P={n:np.stack([expm(gen(n)*t) for t in x]) for n in levels}
    r={n:np.array(moment[n]) for n in levels}
    beta=[]; rows=[]
    for i in range(16):
        even,odd=r[2]; e4,eo,o4=r[4]
        term=cov(q,sd,r[2],r[4][::2])
        total=term[1]*np.sinh(B)/B+term[0]*(np.cosh(B)-1)/B
        beta.append(total)
        if verbose:print(i,even,odd,e4,eo,o4,total)
        rows.append(np.r_[r[2],r[4]])
        nxt={}
        for n in levels:
            # E[M 1_gamma>t]
            charge=np.broadcast_to(r[n],(len(p),len(r[n]))).copy()
            for k in levels:
                if k<=n:continue
                j=np.arange(n//2+1)*k/n
                a=j.astype(int);t=j-a
                z=r[k][a]**(1-t)*r[k][np.ceil(j).astype(int)]**t
                charge=np.minimum(charge,z**(n/k)*p[:,None]**(1-n/k))
            if 2*n in r:charge=np.minimum(charge,
                cov(p[:,None],np.sqrt(p*(1-p))[:,None],r[n],r[2*n][::2]))
            if chord:data=r[n]+(P[n][-1]-np.eye(len(r[n])))@(np.diff(x)@charge)/B
            else:data=r[n]+np.einsum('ijk,ik->j',np.diff(P[n],axis=0),charge)
            if 2*n in r:
                fg=cov(.113344/32,.000982446,r[n],r[2*n][::2])
                opt=r[n]+((P[n][-1]-np.eye(len(r[n])))/B)@fg
                data=np.minimum(data,opt)
            nxt[n]=data
        r=nxt
    return np.mean(beta),np.mean(rows,axis=0)
if __name__=='__main__':
    for top in (4,6,8,10):print('n, average charge, moments',top,*run(top=top,verbose=top==6))
    print('optimized q, sd')
    for top in (4,6,8,10):print('n, average charge, moments',top,*run(q=.000102,sd=.000046,top=top))
