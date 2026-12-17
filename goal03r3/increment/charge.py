"""Contract Gibbs products before pricing the actual single-triangle variance."""
from flow import *
from flow import rates as base_rates
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'adjoint'))
import power
iv.dps=47
S=power.covariance()
W=R('.213')
assert W**2>R('.228682')**2-R('.00719710')
def value(i):
    return S if i==0 else 1/R(q[i])
def shift(mean,rms):
    # T>=0, E T <= mean, E T^2 <= rms^2. The joint upper envelope is concave.
    if rms**2>(1+W*W)*mean**2:return mean+W*sqrt(rms**2-mean**2)
    return min((mean+W*rms).b,(rms*sqrt(1+W*W)).b)
def pair4(j,k):
    # Squared orbit average of 12 products.
    return sqrt(1+1/R(n[j])+1/R(n[k])+1/R(12))/(q[j]*q[k])
def pair2(j,k):
    return min((value(j)*q[j]).b,(value(k)*q[k]).b)/(q[j]*q[k])
def single(i):
    return sqrt(shift(value(i),sqrt(1+1/R(n[i]))/q[i]))
def together(j,k):
    return sqrt(shift(pair2(j,k),pair4(j,k)))
@lru_cache(None)
def dirf(i):
    H=R(q[i])
    xg=sqrt((2+2*H*value(i)+2*R('4.26')*sqrt(R(2))/H)/4)
    drift=h*(2*xg+h*gnorm(i,4)**2)
    mean=value(i)-2*h+h*h*gnorm(i,2)**2
    return (drift**2+4*h*mean+4*h*h)/2
def lagpair(j,k,l):
    if not l:return together(j,k)
    x=pair2(j,k)+l*sqrt(dirf(j)*dirf(k))
    y=R(0)
    # Count shared legs. Ordered, independent triangle labels in the second moment.
    for a0,b0,p in ((True,True,1/R(12)),(True,False,1/R(n[j])-1/R(12)),
            (False,True,1/R(n[k])-1/R(12)),(False,False,1-1/R(n[j])-1/R(n[k])+1/R(12))):
        y+=p*sqrt(R(24 if a0 else 4)*(24 if b0 else 4))
    return sqrt(shift(x,sqrt(y)/(q[j]*q[k])))
def noise_product(i,k):
    # independent forward innovations, without independence under the weighted law
    x=value(i)
    y=pair4(i,k)*q[k]
    return sqrt(shift(x,y))
def early_delta(j,k,l):
    if l==0:return R(0)
    # z_k-x_k = t*(eta_k-eta'_k)+h/2*(G_k(z)-G_k(x)).
    f=noise_product(j,k)
    u=nm(('x',j),('z',k))
    # x_j eta'_k decomposed by the other endpoint. The two backward coordinates are independent.
    t=sqrt(h*l/2)
    corr=t*(nm(('z',j),('z',k))+sqrt(1+2*W))+h*nm(('g',j),('z',k))
    return t*(f+min(u.b,(f+corr).b))+h*nm(('x',j),('g',k))
def gauss_mixed(i,j,k,l):
    # Match G_i and the two legs by Holder; equal-time B products use (1).
    def pair(w):
        return sum(sqrt((v((m,i),4)*sqrt(2/R(q[j]*q[k])))**2+
                     w*(v((m,i),8)*R(24)**R('.25')/sqrt(R(q[j]*q[k])))**2) for m in ('g','f'))
    return min(pair(W).b,nm(('B',i),('x',j),('x',k)).b)
def norm(i,l,work):
    assert 0<=l<=4
    j,k=(i+1)%3,(i+2)%3
    r=max(0,3-l)
    A,B,C=c[i]*a[i]**r,c[j]*b[j]**r,c[k]*b[k]**r
    extra=(('B',i),) if work else ()
    step=h/2 if work else (h if l<4 else R(0))
    def xy(j,k,L):
        if work:return gauss_mixed(i,j,k,L) if not L else nm(*extra,('x',j),('x',k))
        return lagpair(j,k,L)
    def drift(j,k):
        return nm(*extra,('x',j),('B',k))
    def mixed(j,k):
        return xy(j,k,l)+step*drift(j,k)
    def diff(j,k):
        if l==0:return step*drift(j,k)
        p=nm(*extra,('x',j),('g',k))
        y=nm(*extra,('x',j),('f',k))
        z=nm(*extra,('x',j),('z',k))
        v0=sqrt(2*h*l)*z+max(h/2,h-step,step)*p+step*y
        if work:return v0
        return min(v0.b,(early_delta(j,k,l)+(max(h-step,step)-h)*p+step*y).b)
    def part(t,u):
        return abs(A-t-u)*xy(j,k,0)+abs(B-t)*mixed(j,k)+abs(C-u)*mixed(k,j)+abs(t)*diff(j,k)+abs(u)*diff(k,j)
    t=min(A,B)
    u=min(A,C)
    return min(x.b for x in (choose(i,l,work),part(0,0),part(A,0),part(0,A),part(t,min(C,A-t)),part(min(B,A-u),u),part(B,C)))
def frame(i):
    j,k=(i+1)%3,(i+2)%3
    A,B,C=c[i],c[j],c[k]
    outer=norm(i,4,False)
    # Change from outer triangle x to z around the common interior readout y.
    # -A x_j x_k + B x_j y_k + C x_k y_j. Subtract its value at x=y.
    # Expansion in x-y leaves a single quadratic remainder.
    d=early_delta(k,j,4)*abs(B-A)+early_delta(j,k,4)*abs(C-A)
    def jump(l):
        return (sqrt(8*h)*R(2)**R('.25')+h*gnorm(l,4),sqrt(8*h)*R(24)**R('.125')+h*gnorm(l,8))
    d0,d1=jump(j);e0,e1=jump(k)
    d+=A*sqrt((d0*e0)**2+W*(d1*e1)**2)
    return nu[i]*(2*outer**2+12*min(d.b,outer)**2)/32
def detail(verbose=False):
    dm=[]
    for l in range(4):
        lin=h*sum(norm(i,l,False)**2 for i in J)
        move=h*h/2*sum(norm(i,l,True) for i in J)**2
        quad=2*h*h*sum((c[i]*b[i]**(3-l)*single(i))**2 for i in J)
        dm.append((lin+move+quad)/16)
        if verbose:print('lag, sqrt linear, drift, quad',l,*[float(sqrt(x).b) for x in (lin,move,quad)])
    one=sum(frame(i) for i in J)
    _,two,three=noise()
    if verbose:print('one, two, three',*[float(t.b) for t in (one,two,three)])
    return dm,one+two+three
def total2(drift=None,verbose=False):
    if drift is None:
        drift=[d for d,_ in base_rates(['.474314','.455066','.435090'],['.549428','.549526','.550011'])]
    mv,nx=detail(verbose)
    y=R(0)
    for d,x in list(zip(drift,mv))*4:y=sqrt((y+d)**2+x)
    return (y*y+nx+fees()[1]).b
if __name__=='__main__':
    M=total2(verbose=True)
    print('second upper',M)
    print('KL lower', (2*(R('.0004321686')/250)**2/M).a)
