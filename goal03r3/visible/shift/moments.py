"""Deterministic estimates for the weak-adjoint trial at time 48."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'weakdual'))
from trialprice import coefficients,R,iv,lru_cache,comb,factorial,mgf
from collections import Counter
iv.dps=35
sq=iv.sqrt
def up(x):return x.b if hasattr(x,'b') else R(x)
def num(x):return float(up(x))
@lru_cache(None)
def row():return coefficients()
def vars0(n=48):
    count,K,q,link,key,rows=row()
    A,W,D=rows[n]
    s=(0,0,0)
    tau=R('.24')
    b={i:R(1+K[i]) for i in count}
    vmax={i:1/b[i] for i in count}
    vmax[s]=R('.395551')
    tr=sum(n*vmax[i] for i,n in count.items())
    vmin={i:1/(b[i]+tr/2) for i in count}
    assert min(w.a for w in W.values())>=0
    def linear(V):return A+3*sum(cnt*W[key(i,i,s)]*(V[i]-1/q[i]) for i,cnt in count.items())
    low,high=linear(vmin),linear(vmax)
    v3=sum(6*cnt*W[key(i,j,k)]**2*vmax[k]/(b[i]*b[j]) for (i,j,k),cnt in link.items())
    z=A*A/q[s]+sum(6*cnt*W[key(i,j,k)]**2/(q[i]*q[j]*q[k]) for (i,j,k),cnt in link.items())
    assert R('.02')<z<R('.05')
    var0=sum(2*cnt*(D[i]/b[i])**2 for i,cnt in count.items())
    avg0=sum(cnt*abs(D[i])*max(up(abs(vmin[i]-1/q[i])),up(abs(vmax[i]-1/q[i]))) for i,cnt in count.items())
    radial=sq(var0+avg0**2)
    assert high>low>0
    return z,vmin[s],low,high,v3,radial
@lru_cache(None)
def moments(delta='2.0',n=48):
    count,K,q,link,key,rows=row()
    A,W,D=rows[n]
    s=(0,0,0)
    g=R(delta)
    Q={i:g+K[i] for i in count}
    Z=R('1.273')
    for i,m in count.items():Z*=sq(Q[i]/(K[i]+2))**m
    ratio=iv.exp(R('1.5')*(g-1)**2)/Z
    assert min(w.a for w in W.values())>=0
    l=(A+3*sum(cnt*W[key(i,i,s)]*(1/Q[i]-1/q[i]) for i,cnt in count.items()))/sq(g)
    B={i:3*W[key(i,i,s)]/(Q[i]*sq(g)) for i in count}
    tr=Counter()
    for (i,j,k),cnt in link.items():tr[k]+=cnt*36*W[key(i,j,k)]**2/(Q[i]*Q[j]*Q[k])
    v=sum(tr.values())
    r=max(up(t/count[i]) for i,t in tr.items())
    @lru_cache(None)
    def g0(p):
        if p==0:return R(1)
        return sum(comb(p-1,j-1)*factorial(j-1)*2**(j-1)*sum(m*B[i]**j for i,m in count.items())*g0(p-j) for j in range(2,p+1))
    @lru_cache(None)
    def ug(p):
        if p==2:return sq(l*l+v/6)
        k=2*((p+3)//4)
        G=(v+(p-2)*r+(p-2)*mgf(p,v,r))/2
        z=(4*l*g0(k)**(R(1)/k)+G)/3
        a=sq((p-1)*(l*l+z))
        c=l*l*ug(p-2)**(p-2)
        for _ in range(20):a=((p-1)*(c+z*a**(p-2)))**(R(1)/p)
        return a
    assert l>0
    return [ratio*ug(p)**p for p in (2,4,6,8,10,12)]
def verify():
    z,vmin,lo,hi,v3,radial=vars0()
    assert z<R('.03138') and vmin>R('.35949') and lo>R('.24') and hi<R('.27463')
    assert v3<R('.005497') and radial<R('.001375')
    print('z, var0 lower, grad min and max, v3, radial',*map(num,vars0()),flush=True)
    for i,(q,lim) in enumerate([('2','.02758'),('2.1','.01081'),('2.3','.00587'),('2.4','.00494')],1):
        m=moments(q)[i]
        assert m<R(lim)
        print('Gaussian offset, power, moment upper',q,2*i+2,m.b,flush=True)
if __name__=='__main__':verify()
