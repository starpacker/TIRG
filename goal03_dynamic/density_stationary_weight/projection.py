"""Screen real-field Hessian / scalar Gram. Search alone is not a certificate."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'density_sos'))
from model import *
from fractions import Fraction as F
m=F('2.974')
b0=F('.824')
@cache
def g(k):
    s=sum(k)
    return (s*s-2*sum(x*x for x in k)+m*s)/(100*(s+3*m))
@cache
def key2(i,j,u,v):
    a,b,c,d=moves(i),moves(j),moves(u),moves(v)
    return ((np.minimum(a,c)*128+np.maximum(a,c))*16384+np.minimum(b,d)*128+np.maximum(b,d)).min()
@cache
def key1(i,j,k):
    a,b,c=moves(i),moves(j),moves(k)
    return ((a*128+np.minimum(b,c))*128+np.maximum(b,c)).min()
@cache
def initial(kind):
    pairs=defaultdict(list)
    for i,j in (product(ball,repeat=2)if kind==0 else combinations_with_replacement(ball,2)):
        k=add(i,j)
        if k==canon(k):pairs[k].append((i,j))
    keys={};cols=[];sizes=[]
    for idx,k in enumerate(sorted(pairs)):
        n=len(pairs[k]);c=K(k)<=81
        sizes.append(n+c)
        for a,(i,j) in enumerate(pairs[k]):
            d=1+int(kind and i!=j)
            for r,(u,v) in enumerate(pairs[k][:a+1]):
                w=key2(i,j,neg(u),neg(v)) if kind==0 else key((i,j,neg(u),neg(v)))
                b=(1+(r!=a))*orbit(k)*d*(1+int(kind and u!=v))
                cols.append((idx,a,r,keys.setdefault((4,w),len(keys)),b,F(1),0,orbit(k)*(1+(r!=a))))
            if c:
                w=key1(i,j,neg(k)) if kind==0 else key((i,j,neg(k)))
                b=orbit(k)*d
                v=g(tuple(sorted((K(i),K(j),K(k)))))
                cols.append((idx,a,n,keys.setdefault((3,w),len(keys)),b,v,1,orbit(k)*2))
    return pairs,sizes,cols
def problem(kind,fee,slack=1e-6):
    P,sizes,c=initial(kind)
    i,a,r,z,b,_,h,w=np.asarray(c,dtype=np.int64).T
    V=np.array([float(k[5])for k in c])
    t=np.where(h==1,V*(2 if not kind else -4),1.)
    norm=np.bincount(z,b*b/w)
    goal=np.bincount(z,b*t)
    pm=(b/w)/norm[z]
    offsets=np.cumsum([0]+[m*m for m in sizes])
    n=np.array(sizes)[i]
    f=offsets[i]+a*n+r
    e=offsets[i]+r*n+a
    anchors=np.array([offsets[j+1]-1 for j,p in enumerate(sorted(P)) if K(p)<=81])
    diag=np.array([float(fee(K(p)))for p in sorted(P) if K(p)<=81])
    assert len(set(f)|set(e)|set(anchors))==offsets[-1]
    def project(u):
        x=(u[f]+u[e])/2
        y=x+pm*(goal-np.bincount(z,b*x))[z]
        y0=u.copy()
        y0[f]=y;y0[e]=y;y0[anchors]=diag
        return y0
    def mats(u):return [u[offsets[j]:offsets[j+1]].reshape(m,m) for j,m in enumerate(sizes)]
    def cone(u):
        y=np.empty_like(u)
        for d,m in zip(mats(y),mats(u)):
            l,v=np.linalg.eigh(m)
            d[:]=(v*np.maximum(l,slack))@v.T
        return y
    def residual(x):return min(np.linalg.eigvalsh(m)[0] for m in mats(x))
    def run(it=500):
        x=project(np.zeros(offsets[-1]))
        for j in range(it):
            y=project(x)
            if j%100==0:
                v=residual(y)
                print(kind,j,v,flush=True)
                if v>0:return y[f]
            u=cone(2*y-x)
            x+=1.6*(u-y)
        print(kind,it,residual(y),flush=True)
        return y[f]
    return run
if __name__=='__main__':
    for kind in (1,0):problem(kind,lambda k:2+.06*k if kind else .5+.7*k)()
