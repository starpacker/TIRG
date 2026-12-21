"""Average under the OU kernel used as a center, including P."""
from stencil import *
from functools import cache
@cache
def average(a,b):
    a*=h;b*=h
    assert 0<a<1 and 0<b<2
    if a==b:
        v=expon(a)
        lo,t=v
    else:
        a,b=sorted([a,b])
        def bracket(y):
            m=sum((-y)**i/fac(i)for i in range(26))
            return m,m+y**26/fac(26)
        x,y=bracket(a),bracket(b)
        lo,t=(x[0]-y[1])/(b-a),(x[1]-y[0])/(b-a)
    v=F(ceil(t*10**16),10**16)
    assert 0<lo<=t<=v<1 and v-lo<F(2,10**16)
    return v
def price(w):
    v=view('A');visible=set(v+[neg(j)for j in v])
    out={}
    for k,Q in polys():
        m,f=stencil(k,visible,w)
        for i in m:
            j=diff(k,i)
            r=average(q[k],q[i]+q[j])
            assert abs(r-avg(k,i,j))<F(2,10**16)
            m[i]*=avg(k,i,j)
        z,c=contraction(k,m,F())
        Z=Counter({W:x*average(q[k],sum(q[u]for u in W)) for W,x in Q.items()})
        c-=Z.pop((k,),F())
        z.subtract(Z)
        a=norm(z,k)
        data=load('density_odd_center/center.json')[str(K[k])]
        out[str(K[k])]=dict(**a,words=len(z),c=str(c),n4=fmt(sq(F(data['four_sq']))))
    return dict(w=str(w),rows=out,rms=fmt(sq(2*sum(F(y['mu2'])for y in out.values()))))
if __name__=='__main__':
    print(json.dumps(price(F(sys.argv[1])),indent=1))
