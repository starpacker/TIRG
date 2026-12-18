"""Lower cost of the actual passive anti-edge. No sampled proposals."""
from pathlib import Path
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'orthogonal/powerloss'))
from price_b import mass,W,dirichlet as D,radii,noise,R,sqrt,iv
from dirichlet import lag,alpha,cubic,P,h,c,q,J,beta,I,M
from pair import var,applied
iv.dps=44
def pair_lo(j,k):
    mean=1/(q[j]+beta/2)
    weighted=beta+sqrt(applied(I[j],(0,0,0))/(q[j]*mean))
    return (mean/(q[k]+weighted/2)).a

def row(i,l,readout=False):
    j,k=(i+1)%3,(i+2)%3
    if readout:
        assert l==4
        a,B,C=c[i],c[j],c[k]
        b=d=R(0)
    else:
        a=c[i]*P.a[i]**(3-l)
        b=c[j]*P.b[j]**(3-l)
        d=c[k]*P.b[k]**(3-l)
        B=b*alpha[k];C=d*alpha[j]
    T=B+C-a
    x,y,z=P.a[j],P.a[k],P.b[i]
    leading=a*a+B*B+C*C+2*B*C*z**l-2*a*(B*y**l+C*x**l)
    assert leading>0
    u=D.bound(i)
    def res(j,k):return h*D.geom(P.a[k],l)*D.drift2(k)*sqrt(2/R(q[j]**2*q[k]))
    shift=2*B*C*h*D.geom(z,l)*sqrt(u)*D.anti(i)+2*a*(B*res(j,k)+C*res(k,j))
    lo=max(pair_lo(j,k),pair_lo(k,j))
    price=leading*lo-(B*B+C*C)*D.offdiag(j,k,l)-shift
    drift=b*P.xnorm(j,4)*cubic(k,4)+d*P.xnorm(k,4)*cubic(j,4)
    assert price>0 and sqrt(price)>h*drift
    lower=(sqrt(price)-h*drift)**2
    w,g=noise.jump(j,k,l)[1],noise.jump(k,j,l)[1]
    U=P.pair4(j,k)
    V=P.product_price(j,k,l) if l else U
    one=a*max(R(0),(-T).b)*U+(B+C)*max(R(0),T.b)*V+a*(B*w+C*g)
    two=(abs(T)*sqrt(U)+B*sqrt(w)+C*sqrt(g))**2
    dr=b*P.xnorm(j,8)*cubic(k,8)+d*P.xnorm(k,8)*cubic(j,8)
    top=(sqrt(min(one.b,two.b))+h*dr)**2
    # Single triangle versions of the same bounds for the Gaussian covariance.
    def jump(j,k):
        if l==0:return R(0)
        t=sqrt(h*l/2)
        x=(sqrt(R(2))+R(24)**R('.25'))/sqrt(R(q[j]))
        return (2*(t*x+h*P.xnorm(j,8)*cubic(k,8))/(1+alpha[k]))**2
    U=R(2)/(q[j]*q[k])
    V=sqrt(R(24))/(q[j]*q[k]) if l else U
    w,g=jump(j,k),jump(k,j)
    one=a*max(R(0),(-T).b)*U+(B+C)*max(R(0),T.b)*V+a*(B*w+C*g)
    two=(abs(T)*sqrt(U)+B*sqrt(w)+C*sqrt(g))**2
    single=(sqrt(min(one.b,two.b))+h*dr)**2
    return lower.a,top.b,single.b
def price(verbose=False):
    u=R(0)
    drift=lag.drifts()
    for l in range(4):
        low,high,single=zip(*(row(i,l) for i in J))
        a,b=sum(low),sum(high)
        trace=(sum(single)**2+3*single[0]**2+single[1]**2)/12
        reject=sqrt(D.kappa*(b*b+2*min(trace.b,(b*b).b)))
        V=h*max(R(0),(a-reject).a)
        u=sqrt(max(R(0),(u-drift[l]).a)**2+V)
        if verbose:print('lag, passive Gaussian linear lower, rejection charge, innovation, drift, propagated',l,*[float(z.mid) for z in (h*a,h*reject,V,drift[l],u)])
    m=u*u/4-R('.75')*sum(drift)**2
    if verbose:print('edge to passive, adjacent correction',*[float(v.mid) for v in (m,R('.75')*sum(drift)**2)])
    return m.a
if __name__=='__main__':
    price(True)
    W.M.rebase.guard()
