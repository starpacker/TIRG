"""A matrix of linear hidden shifts for the conditional covariance."""
from visible import *
from itertools import combinations
def obs(cam):
    W=[modes[a]for a in ('adc' if cam=='A'else 'ade')]
    return W+[neg(i)for i in W]
def force(cam,k,s):
    A={h:v for h,v in defect(k,s).items() if set(h)-set(obs(cam))}
    A[k,]=F(17 if s==1 else 23,40)
    return A
def fields(cam,s,cut=9,mx=0,mode='all'):
    O=obs(cam)
    d={k:Counter()for k in O}
    for k in O:
        A=force(cam,k,s)
        for i in q:
            j=diff(k,i)
            if i in O or j not in q or K[i]<cut or K[j]<mx:continue
            if mode=='hid' and j in O:continue
            Q=q[i]+(q[j] if j not in O and K[j]>=cut else F(0))
            d[k][i]=A[tuple(sorted((i,j)))]/Q
    return d
def source(cam,s,b,k,l):
    R=Counter()
    for h,v in force(cam,k,s).items():
        for i,w in legs(h):
            if neg(i)not in b[l]:continue
            p=diff(l,neg(i))
            t=v*b[l][neg(i)]
            R[tuple(sorted(w+(p,)))]+=t
            if neg(p)in w:
                a=w.index(neg(p))
                R[w[:a]+w[a+1:]]+=w.count(neg(p))*t/q[p]
    return R
def data(cam,s,b):
    O=obs(cam)
    G={(k,l):source(cam,s,b,k,l)for k in O for l in O}
    tr=Counter()
    for k in O:tr.update(G[k,neg(k)])
    E=F()
    for k in O:
        for l in O:
            U=G[k,l].copy();U.update(G[l,k])
            E+=cov(U)/4
    S=E-cov(tr)/6
    a=Counter()
    for h,v in tr.items():
        a[canon(bytes(idx[i]for i in h))]+=v
    return tr[()],S,a
def screen(cam,s,cut=9,mx=0,mode='all'):
    b=fields(cam,s,cut,mx,mode)
    m,e,T=data(cam,s,b)
    D=sum(weight(h)*v*v for h,v in T.items()if h)
    p=sq((1+sigma**2)*F(5,6)*e)
    z=F(5,6)*(m-sigma*sq(D))-p
    r=F(5,6)*sum(center(h)*v for h,v in T.items())-p
    print(cam,s,cut,mx,mode,'tr,err,hs',float(m),float(sigma*sq(D)),float(p),'floor,ideal',float(z),float(r),flush=True)
if __name__=='__main__':
    for s in (-1,1):
        for t,v,mode in [(0,0,'all'),(9,0,'all'),(9,9,'all'),(9,9,'hid'),(27,27,'all'),(36,36,'all')]:screen('A',s,t,v,mode)
