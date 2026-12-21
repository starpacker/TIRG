"""Independent diagnostic. Dense conditional Gaussian vectors and two-dimensional quadrature."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from score import *
from math import factorial
from itertools import permutations
def check(c,n):
    y=np.arange(5)*.004
    z,a=np.polynomial.legendre.leggauss(n)
    t=np.concatenate([i*.004+.002*(z+1)for i in range(4)])
    w=np.tile(.002*a,4)
    rows=[]
    for i,r in enumerate(t):
        for k in range(4):
            L,R=.004*k,min(.004*(k+1),r)
            if L>=R:continue
            rows.extend((r,(R+L)/2+(R-L)*x/2,w[i]*v*(R-L)/2)for x,v in zip(z,a))
    r,s,mass=np.array(rows).T
    @lru_cache(None)
    def vec(k,idx,f):
        v=float(q[k])
        G=np.exp(-v*np.abs(y[:,None]-y[None,:]))/v+np.eye(5)*float(noise()[rates[k]])
        e,Q=np.linalg.eigh(G)
        l=[t,r,s][idx]
        d=y[None,:]-l[:,None]
        base=np.exp(-v*np.abs(d))*(1/v if f==0 else 2*(d*f>0))
        return base@(Q/np.sqrt(e))@Q.T
    out=defaultdict(lambda:np.zeros((2,)+(5,)*(4 if c=='A'else 3)))
    for modes,h0,u in sched(c):
        d=int(u is not None)
        if not d:
            weight=float(h0/h)*w
            v=[vec(k,0,int(j==0))for j,k in enumerate(modes)]
        else:
            weight=float(h0/h**2)*mass*np.exp(-u/500*(r-s))
            v=[vec(k,i,f)for k,i,f in zip(modes,[1,1,2,2],[1,0,-1,0])]
        ix=[0]
        arg=[weight,ix]
        for j,vj in enumerate(v):arg.extend([vj,[0,j+1]])
        perm=sorted(range(len(modes)),key=lambda i:modes[i])
        A=np.einsum(*arg,[j+1 for j in perm],optimize=True)
        out[tuple(sorted(modes))][d]+=A
    res=Counter()
    for W,(a,b) in out.items():
        perms=[p for p in permutations(range(len(W)))if tuple(W[i]for i in p)==W]
        for key,u in [('static',a),('history',b),('total',a+b)]:
            v=sum(u.transpose(p)for p in perms)/len(perms)
            res[key]+=len(perms)*np.sum(v**2)/2
            if key=='total':
                assert np.abs(v+v[(slice(None,None,-1),)*len(W)]).max()<1e-13
    ref=load('density_filter_movie/checked.json')[c]['charges']['all']
    for k,val in res.items():
        mid=sum(map(float,ref[k]))/2
        assert abs(val-mid)<max(1.e-23,mid*1.e-10)
    print(c,n,'independent quadrature',res)
if __name__=='__main__':
    for c in 'AB':
        for n in (7,11):check(c,n)
