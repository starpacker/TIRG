from itertools import product
from math import prod,sqrt,factorial
import numpy as np

def terms():
    w=np.array([x for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9])
    K=9*np.sum(w*w,1)
    f=(w+10)@[441,21,1]
    c=10*(441+21+1)
    index=np.full(2*c+1,-1)
    index[f]=np.arange(123)
    v=f[:,None]+f[None,:]-c
    a=np.where(K==45,np.left_shift(1,np.minimum(np.arange(123),122-np.arange(123))),0)
    out={}
    for k in range(123):
        m=index[2*c-v-(f[k]-c)]
        i,j=np.nonzero((m>=0)&((a[k]^a[:,None]^a[None,:]^a[m])!=0))
        n=np.sort(np.stack((i*0+K[k],K[i],K[j],K[m[i,j]]),1),1)
        q,num=np.unique(n,axis=0,return_counts=True)
        for r,h in zip(q,num):out[tuple(r)]=out.get(tuple(r),0)+int(h)
    return out
def variance():
    out=terms()
    m=np.zeros(4)
    for key,rows in out.items():
        k=np.asarray(key)
        q=k+1
        s=np.array(list(product((0,1),repeat=4)))
        x=1-s
        b=np.where(s,.002*np.where(k==0,1.1,1.0001)**2,1/(q+.6))
        d=s-.001*q*x
        y=x+d
        a=np.prod(d,1)
        for j in range(4):a=a+np.prod(np.concatenate([d[:,:j],x[:,j:j+1],d[:,j+1:]],1),1)/2
        g=.0005*sum(q)*(np.prod(x,1)-np.prod(y,1))
        m+=np.stack([a*a,g*g,(a+g)**2,(a-g)**2])@(np.prod(b,1)*rows)/24
    print('keys,total ordered terms, rms trap,gradient,sum,difference',len(out),sum(out.values()),np.sqrt(m))
if __name__=='__main__':variance()


def powers():
    w=np.array([x for x in product(range(-3,4),repeat=3) if sum(i*i for i in x)<=9])
    K=9*np.sum(w*w,1)
    f=(w+10)@[441,21,1]
    c=10*(441+21+1)
    index=np.full(2*c+1,-1);index[f]=np.arange(123)
    v=f[:,None]+f[None,:]-c
    a=np.where(K==45,np.left_shift(1,np.minimum(np.arange(123),122-np.arange(123))),0)
    out={}
    for h in range(123):
        m=index[2*c-v-(f[h]-c)]
        i,j=np.nonzero((m>=0)&((a[h]^a[:,None]^a[None,:]^a[m])!=0))
        seq=np.column_stack((i*0+h,i,j,m[i,j]))
        kh=np.sort(K[seq],1)
        code=np.column_stack((kh,K[seq[:,0]],np.sort(abs(w[h]+w[i]),1)))
        q,num=np.unique(code,axis=0,return_counts=True)
        for r,g in zip(q,num):out[tuple(r)]=out.get(tuple(r),0)+int(g)
    from collections import Counter
    c1=Counter();c2=Counter();e=0
    for key,rows in out.items():
        k=np.asarray(key[:4]);q=k+1
        s=np.array(list(product((0,1),repeat=4)))
        x=1-s
        b=np.where(s,.002*np.where(k==0,1.1,1.0001)**2,1/(q+.6))
        d=s-.001*q*x
        y=x+d
        a=np.prod(d,1)
        for j in range(4):a=a+np.prod(np.concatenate([d[:,:j],x[:,j:j+1],d[:,j+1:]],1),1)/2
        g=.0005*sum(q)*(np.prod(x,1)-np.prod(y,1))
        t=((a+g)**2)@(np.prod(b,1)*rows)/24
        e+=t
        c1[key[4]]+=t
        c2[key[5:]]+=t
    shell=np.unique(np.sort(abs(w),1),axis=0)
    ar=[tuple(s) for s in shell]
    for k in c1:c1[k]/=sum(K==k)
    from math import factorial
    for k in c2:c2[k]/=6*2**sum(i!=0 for i in k)/prod(factorial(n) for n in Counter(k).values())
    b=c1.most_common(4);a=c2.most_common(4)
    print('total,singular projected e1,e2',sqrt(e),b,a)
    print('ratios',sqrt(b[0][1]/e),sqrt(a[0][1]/e))
    from math import comb
    u=sqrt(b[0][1]/e);v=sqrt(a[0][1]/e)
    print('check shell9 count may split 81')
    z={0:1.}
    for i in range(1,33):
        t=Counter()
        for r,f in z.items():
            for j,g in enumerate([1,u,v,u,1]):
                if j<=r:t[r+4-2*j]+=f*g*comb(4,j)*comb(r,j)*factorial(j)/sqrt(24)
        z=t
        if i%2==0:print(i,z[0]**(1/i),z[0]**(1/i)*sqrt(e))
