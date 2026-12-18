"""Explore marginal moment dynamics. Higher starting values are planning only."""
from forecast import *
from scipy.linalg import expm
import estimate as est
def pilot(z,top=10):
    x,p=est.grid();B=.55/32
    levels=list(range(2,top+1,2))
    P={n:np.stack([expm(gen(n)*t) for t in x]) for n in levels}
    r={n:np.array(z[n]) for n in levels}
    hist=[];cov=est.cov
    for i in range(16):
        hist.append([float(r[k][-1]) for k in levels])
        nxt={}
        for n in levels:
            charge=np.broadcast_to(r[n],(len(p),len(r[n]))).copy()
            first=B*r[n]
            cuts=np.arange(.12,.55,.005)/32
            for k in levels:
                if k<=n:continue
                j=np.arange(n//2+1)*k/n
                a=j.astype(int);t=j-a
                w=(r[k][a]**(1-t)*r[k][np.ceil(j).astype(int)]**t)**(n/k)
                charge=np.minimum(charge,w*p[:,None]**(1-n/k))
                phi=k/(k-n)
                t=(np.diff(np.maximum(x-cuts[:,None],0)**phi,axis=1)@p)**(1/phi)
                first=np.minimum(first,np.min(cuts[:,None]*r[n]+w*t[:,None],axis=0))
            if 2*n in r:first=np.minimum(first,cov(.111555234/32,.000982446,r[n],r[2*n][::2]))
            delta=gen(n)
            correction=np.maximum(0,np.diff(x)@charge-first)
            data=r[n]+np.einsum('ijk,ik->j',np.diff(P[n],axis=0),charge)-delta@correction
            nxt[n]=data
        r=nxt
    print('top, final E[O^n], time-mean O^2 Holder terms')
    h=np.array(hist)
    print(top,h[-1],np.mean(h[:,:5]**(1/np.arange(1,6)),axis=0))
def show():
    z0,*_=p.data()
    z={n:np.array(list(map(float,m))) for n,m in z0.items()}
    for n in [12,14,16]:z[n]=np.r_[z[10]*(1.3**(n-10)),[.005]*(n//2-5)]
    for n in [10,12,14,16]:pilot(z,n)
    z[8]=np.array([1.01,.036,.004,.0007,.00014])
    z[10]=np.array([1.03,.041,.005,.0008,.00025,.000047])
    for n in [12,14,16]:z[n]=np.r_[z[10]*(1.15**(n-10)),[.00005]*(n//2-5)]
    for n in [10,12,14,16]:pilot(z,n)
if __name__=='__main__':show()
