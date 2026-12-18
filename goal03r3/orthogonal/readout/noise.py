"""Independent readout pricing in the original triangular statistic."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/'capacity'),str(here.parents[2])]
import lag
from lag import J,R,iv,sqrt,h,q,c,P,cubic,alpha,C,mu,prod
from goal03r3.orthogonal.stop import support as H

def delta(i,p):
    return lag.delta(i,4,p)
def jump(j,k,l):
    # Unweighted second and unconditional L4(x,orbit) squared.
    m=lag.jump(j,k,l)
    t=sqrt(h*l/2)
    f=sqrt(P.pair4(j,k)*q[k])
    g=sqrt(P.overlap(j,k)/q[j])
    u=2*(t*(f+g)+h*P.xnorm(j,8)*cubic(k,8))/(1+alpha[k])
    return m,min((u*u).b,P.jump(j,k,l)[1].b)

def lift(m,l,r,s):
    rows=[m+r*l,(H.k*m+s*l)]
    if (1+r*r)*m*m<l*l:rows.append(m+r*sqrt(l*l-m*m))
    rows.append(sqrt(1+r*r)*l)
    return min(v.b for v in rows)

def single(i,r,s,verbose=True):
    import dirichlet as D
    j,k=(i+1)%3,(i+2)%3
    a,b,d=c[i],c[j],c[k]
    T=b+d-a
    v,w=jump(j,k,4)
    f,g=jump(k,j,4)
    v,f=D.jump(j,k,4),D.jump(k,j,4)
    mean=T*T*D.bound(i)+abs(T)*(b+d)*D.offdiag(j,k,4)+a*(b*v+d*f)
    mean=min(mean.b,D.polar(i,4,a,b,d))
    u=P.pair4(j,k)
    y=P.product_price(j,k,4)
    first=a*max(R(0),(-T).b)*u+(b+d)*max(R(0),T.b)*y+a*(b*w+d*g)
    second=(abs(T)*sqrt(u)+b*sqrt(w)+d*sqrt(g))**2
    outer=lift(mean,min(first.b,second.b),r,s)
    outer=min(outer,(C.lowmode(i,4,r)**2).b)
    # Centered pair after conditioning on the common image.
    A,B=P.a[j],P.a[k]
    cross=(1-A**4)*(1-B**4)*D.bound(i)+h*D.geom(A*B,4)*D.anti(i)*sqrt(D.bound(i))
    for leg,other in ((j,k),(k,j)):
        cross+=h*D.geom(P.a[leg],4)*D.drift2(leg)*sqrt(2/R(q[other]**2*q[leg]))
    L=(b-a)**2*f+(d-a)**2*v+2*abs((b-a)*(d-a))*min(sqrt(f*v).b,cross.b)
    penalty=max(R(0),(a*T).b)*(delta(j,4)*delta(k,4))**2
    m=(L+penalty).b
    ell=(abs(b-a)*sqrt(g)+abs(d-a)*sqrt(w)+a*delta(j,8)*delta(k,8))**2
    interior=lift(2*m,sqrt(R(8))*ell,r,s)
    interior=min(interior, lift(2*mean,sqrt(R(8))*min(first.b,second.b),r,s))
    x=P.nu[i]*(2*outer+3*interior)/32
    if verbose:print('leg, outer, interior, current, previous',i,*[float(o.b) for o in (outer,interior,x,P.revised_frame(i))])
    return min(P.revised_frame(i).b,x.b)
def doubles(r,s):
    import dirichlet as D
    total=R(0)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        a,b,d=c[i],c[j],c[k]
        power=lift(D.single(i),sqrt(1+1/R(P.n[i]))/q[i],r,s)
        def diff(l):
            second=l*(2*h+h*h*P.gnorm(i,2)**2)
            fourth=lag.delta(i,l,4)**2
            return lift(second,fourth,r,s)
        total+=P.nu[j]*P.nu[k]*(a*a*(2*power+3*diff(8))+8*((b-d)**2*power+b*d*diff(4)))/32
    return total.b

def cost(r,s,verbose=True):
    one=sum(single(i,r,s,verbose) for i in J)
    _,two,three=P.noise()
    two=min(two.b,doubles(r,s))
    recent=one+two+three
    base=C.noise(r).b
    if verbose:print('noise, one, two, three, new, prior',*[float(v.b) for v in (one,two,three,recent,base)])
    return min(recent.b,base)
if __name__=='__main__':cost(R('.127323615'),R('.095479558'))
