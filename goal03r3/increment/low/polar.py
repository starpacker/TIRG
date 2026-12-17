"""Quadratic polarization before taking the weighted L2 norm."""
from translation import *
from lag_cost import product_price,offdiag
from charge import pair2,pair4,dirf,frame,noise,early_delta,nu
from charge import value as variance

def overlap(j,k):
    counter=R(0)
    for u,v,p in ((1,1,1/R(12)),(1,0,1/R(n[j])-1/R(12)),
                  (0,1,1/R(n[k])-1/R(12)),(0,0,1-1/R(n[j])-1/R(n[k])+1/R(12))):
        counter+=p*sqrt(R((4+20*u)*(4+20*v)))
    return sqrt(counter)

@lru_cache(None)
def jump(j,k,l):
    if not l:return R(0),R(0)
    t=sqrt(h*l/2)
    free=sqrt(variance(j))
    err=t*(1+sqrt(R(2)))+h*gnorm(j,4)*R(2)**R('.25')
    rev=min((sqrt(2/R(q[j]))).b,(free+err).b)
    passive=t*(free+rev)+h*xnorm(j,4)*gnorm(k,4)
    rms1=sqrt(pair4(j,k)*q[k])
    rms2=sqrt(overlap(j,k)/q[j])
    rms=t*(rms1+rms2)+h*xnorm(j,8)*gnorm(k,8)
    return passive**2,rms**2

@lru_cache(None)
def drift(j,k):
    return sum(combine(xnorm(j,4)*value(t,k,4),xnorm(j,8)*value(t,k,8)) for t in 'CF')

def clean(i,l,A,B,C):
    # P is -A xj xk + B xj zk + C xk zj.
    j,k=(i+1)%3,(i+2)%3
    T=B+C-A
    Tplus=max(R(0),T.b)
    Tminus=max(R(0),(-T).b)
    x0=pair2(j,k)
    y0=pair4(j,k)
    v,w=jump(j,k,l)
    s,t=jump(k,j,l)
    e=offdiag(j,k,l)
    upper=T*T*x0+abs(T)*(B+C)*e+A*(B*v+C*s)
    y=product_price(j,k,l)
    first=A*Tminus*y0+(B+C)*Tplus*y+A*(B*w+C*t)
    second=(abs(T)*sqrt(y0)+B*sqrt(w)+C*sqrt(t))**2
    return sqrt(shift(upper,min(first.b,second.b)))

@lru_cache(None)
def linear(i,l):
    r=max(0,3-l)
    j,k=(i+1)%3,(i+2)%3
    A,B,C=c[i]*a[i]**r,c[j]*b[j]**r,c[k]*b[k]**r
    v=h if l<4 else R(0)
    alt=clean(i,l,A,B*(1-v*q[k]),C*(1-v*q[j]))+v*(B*drift(j,k)+C*drift(k,j))
    return min(norm(i,l,False).b,alt.b)

def revised_frame(i):
    j,k=(i+1)%3,(i+2)%3
    A,B,C=c[i],c[j],c[k]
    outer=linear(i,4)
    d=early_delta(k,j,4)*abs(B-A)+early_delta(j,k,4)*abs(C-A)
    def delta(k,p):return sqrt(8*h)*value('z',k,p)+h*gnorm(k,p)
    d+=A*combine(delta(j,4)*delta(k,4),delta(j,8)*delta(k,8))
    new=nu[i]*(2*outer**2+12*min(d.b,outer)**2)/32
    return min(frame(i).b,new.b)

def refined_detail(verbose=False):
    out=[]
    for l in range(4):
        p=h*sum(linear(i,l)**2 for i in J)
        v=h*h/2*work(l)**2
        r=2*h*h*sum((c[i]*b[i]**(3-l)*single(i))**2 for i in J)
        out.append((p+v+r)/16)
        if verbose:print('l, linear legs vs old, linear, displacement',l,*[float((linear(i,l)/norm(i,l,False)).b) for i in J],float(sqrt(p).b),float(sqrt(v).b))
    one=sum(revised_frame(i) for i in J)
    _,two,three=noise()
    if verbose:print('single, two, three',*[float(x.b) for x in (one,two,three)])
    return out,one+two+three

if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
    from goal03r3.increment.low.price import rounded
    from calendar_prices import estimate
    r,loss,extra=rounded()
    m=estimate(r,extra,*refined_detail(True))
    print('second, KL',m.b,(2*((R('.0004406207')-loss)/250)**2/m).a)
