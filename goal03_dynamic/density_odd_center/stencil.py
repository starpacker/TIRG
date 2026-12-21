"""Time-averaged OU part of the true odd transfer, projected through hidden divergence."""
from project import *
def avg(k,i,j):
    # Symmetric complete polynomials for the interval average.
    a=q[k]*h;b=(q[i]+q[j])*h
    assert 0<a<1 and 0<b<1
    s=sum((-1)**l*sum(a**m*b**(l-m)for m in range(l+1))/fac(l+1)for l in range(20))
    v=s+sum(a**m*b**(20-m)for m in range(21))/fac(21)
    r=F(ceil(v*10**16),10**16)
    assert 0<s<=v<=r<1 and r-s<F(2,10**16)
    return r
def profile(k,w,lag=True):
    V=view('A');visible=set(V+[neg(j)for j in V])
    m,f=stencil(k,visible,w)
    L=Counter()
    for i,y in m.items():
        j=diff(k,i)
        if lag:m[i]*=avg(k,i,j)
        L[code(j)]+=2*m[i]**2/q[j]
    if lag:
        for u,v in f.items():f[u]*=avg(k,*u)
    z,c=contraction(k,m,F(0))
    D=norm(z,k)
    f4=fourth(f,k);x4=mon((k,),4)*abs(c)
    return dict(mode=k,words=len(z),linear=str(c),**D,F4_sq=fmt(f4),test4_sq=fmt((sq(f4)+x4)**2)),L
def evaluate(w,lag=True):
    rows={};L=Counter()
    for k in view('A'):
        d,t=profile(k,w,lag)
        L.update(t)
        rows[str(K[k])]=d
    return dict(lag=lag,w=str(w),rows=rows,rms=fmt(sq(2*sum(F(x['mu2'])for x in rows.values()))),
         test4_sq=fmt(2*sum(F(x['test4_sq'])for x in rows.values())),
         L={str(k):fmt(v)for k,v in sorted(L.items()) if v})
if __name__=='__main__':
    print(json.dumps(evaluate(F(sys.argv[1])),indent=1))
