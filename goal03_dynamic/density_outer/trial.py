"""Trial dual Fock bound via full contraction recursion, float only."""
from fock_probe import *
from itertools import product as cartesian
def v(k,u,a,n):
    if k==1:return u*bias/2
    if k==2:return u*lin/4
    if k==3:return ((u-44.174)*u-2*a)/600
    if k==4:return -u/48
@cache
def tensors(k,l):
    z=k-l
    nt=[]
    for i in range(l//2+1):
        ps=[0] if i==0 else (set(c.w) if i==1 else {a+b for a in c.w for b in c.w})
        ps=[p for p in ps if (lambda x,y,z: x>=y>=z>=0)((p+32)%64-32,((p+32)//64+32)%64-32,(p+2080)//4096)]
        mx=0
        for p in ps:
            A=data(p,i)
            B=data(p,l-i)
            if not A.size or not B.size:continue
            A=A[A[:,3]==0]
            B=B[B[:,3]==0]
            if not A.size or not B.size:continue
            u=A[:,0,None]+B[:,0]+z*2.974
            a=A[:,1,None]+B[:,1]+z*2.974**2
            V=v(k,u,a,0)*np.sqrt(A[:,2,None]*B[:,2]/2.974**z)*comb(k,l)
            mx=max(mx,float(np.linalg.norm(V,ord=2)))
        nt.append(mx*mx)
    return [nt[min(i,l-i)] for i in range(l+1)]
def fall(n,i):
    if n<i:return 0
    return fac(n)//fac(n-i)
@cache
def annih(k,l,i,n):
    if n<i:return 0
    V=tensors(k,l)
    B=fall(n,i)*V[i]
    if i==0:return B
    a=fac(i)*V[i]
    for j in range(i):a+=comb(i,j)**2*fac(j)*annih(k,l,i-j,n-i)
    return min(a,B)
@cache
def amp(k,l,s,n):
    r=l-s
    m=n-s+r
    if n<s:return 0
    if r<s:return amp(k,l,r,m)
    if s==0:return annih(k,l,l,m)**.5
    if s==r:return (annih(k,l,s,n)*fall(n,r))**.5
    assert s==1 and r>s
    b=0
    for j in range(r+1):
        u=r-j
        y=min(annih(k,l,s,n-u)*fall(n,u),annih(k,l,u,n-s)*fall(n,s))
        if j==0 and n>=r:y=min(y,amp(k,l,s,n-r+s)**2)
        b+=comb(r,j)**2*fac(j)*y
    return b**.5
def price(n,z,only=None):
    out=Counter()
    for k in range(1,5):
        for l in range(k+1):
            if only and only!=(k,l):continue
            for a in range(min(k-l,z)+1):
                z1=z+k-l-2*a
                zero=comb(k-l,a)*(fall(z,a)*fall(z1,k-l-a))**.5
                for s in range(min(l,n)+1):
                    n1=n+l-2*s
                    if n1==1:continue
                    out[n1,z1]+=zero*comb(l,s)*amp(k,l,s,n)
    return out
def table(N=9,S=(9,10),lam=0,Z=13):
    col=[(n-z,z) for n in S for z in range(min(n,Z)+1) if n-z!=1]
    rows=sorted(set(k for nz in col for k in price(*nz)))
    E=np.array([max(lam,(n+z)*2.974+(n+n%2)*9) for n,z in col])
    B=40.50+.68262*E
    V=np.array([[price(*nz)[k] for nz in col] for k in rows])
    ix=[rows.index(x) for x in col]
    W=E**.5/(40.49+.68261*E)
    W=np.maximum(W,(np.abs(E)<60)/(4*40.49*.68261)**.5)
    Q=np.linalg.norm(W[:,None]*(V[ix]+np.diag(B))*W,ord=2)
    R=np.linalg.norm(V*W,ord=2)
    return Q,R,V,E
if __name__=='__main__':
    for k in range(1,5):
        for l in range(k+1):
            print(k,l,np.around(np.sqrt(tensors(k,l)),4),[round(comb(l,s)*amp(k,l,s,9),2) for s in range(l+1)])
    for K in [0,144,180,240,320]:
        for Z in [0,2,10]:
            Q,R,V,E=table(lam=K,Z=Z)
            print(K,Z,Q,R,(2*Q**.5+R)**2)
