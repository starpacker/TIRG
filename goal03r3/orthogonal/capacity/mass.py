"""Conditional mass and positive-semidefinite constraints for the 12-triangle variance."""
from charged import J,R,iv,sqrt,h,q,c,P,cubic,alpha,lru_cache
from accepted import n,mu,dual,gate
from normal import cdf,step
from math import comb,prod

def sig(k,i):
    return sqrt(2*h*sum(alpha[i]**(2*j) for j in range(k)))
def D(i,k):
    return c[i]-c[i-1]*alpha[(i+1)%3]**k-c[(i+1)%3]*alpha[i-1]**k
@lru_cache(None)
def rows(k):
    p=[(D(i,k)*sig(k,i))**2/(q[i-1]*q[(i+1)%3]) for i in J]
    b=[(c[i]*sig(k,i-1)*sig(k,(i+1)%3))**2/q[i] for i in J]
    return p+b

def components(g):
    # upper T^2, centered quadratic, conditional HS^2 in a common basis
    X,Y=g[:3],g[3:]
    x,y=sum(X),sum(Y)
    p2=2*x*x+2*sum(z*z for z in X)
    b2=y*y+sum(z*z for z in Y)
    pb=x*y+sum(X[i]*(y-Y[i]) for i in J)
    diag=(p2+2*pb+b2)/48
    var=(2*p2+16*pb+5*b2)/48
    base=diag+7*(x+y)**2/48
    matrix=diag
    for i in J:
        j,l=i-1,(i+1)%3
        t,s,r=X[i],Y[j]+Y[l],X[j]+X[l]+Y[i]
        same=1/R(n[i])-1/R(12)
        non=((x+y)**2+r*r)/4
        add=(2*t*t+s*s+2*t*s)/4+(sqrt(X[j]*Y[l])+sqrt(X[l]*Y[j]))**2/2
        base+=same*non
        var+=same*add
        matrix+=same*X[i]**2/4
    return base,var,matrix

def eighth(g):
    diag=(R(105*24**2)/16)**(1/R(8))*sqrt(sum(g[:3]))
    diag+=(R(35*24**3)/128)**(1/R(8))*sum(sqrt(v) for v in g[3:])
    return diag**8

def plus(P,T):
    # E[(P Z^2-T)_+], Z standard normal
    z=sqrt(T/P)
    i=int(float(z.mid)*step)
    assert 3<i<18*step-4 and R(i-3)/step<z and z<R(i+3)/step
    phi=iv.exp(-z*z/2)/sqrt(2*iv.pi)
    tail=R([cdf(i+3).a,cdf(i-3).b])
    return (2*(P*z*phi+(P-T)*tail)).b

def regular(r,verbose=False):
    w=[comb(4,k)*r**(4-k) for k in range(1,5)]
    s=sum(w)
    assert s>1
    W=[rows(k) for k in range(1,5)]
    V=[sum(a*x for a,x in zip(w,row)) for row in zip(*W)]
    a=R('.85')
    def lift(i):
        t=R('.31')*V[i]
        return t+sum(b*plus(x[i],t*a) for b,x in zip(w,W))
    G=[lift(i) for i in J]+[x/(2*(1-a)) for x in V[3:]]
    matrix=sqrt(components(G)[2])
    d=R('.42')
    A=1+(1/d-1)/s
    B=((1-d)*(s-1)+1/d-1)/s**2
    # After selecting the best unit mass, trace^2 has signed cross terms.
    # Verify nonnegative coefficients BEFORE the static moment comparison.
    for i in range(6):
        for j in range(6):
            assert A*sum(a*x[i]*x[j] for a,x in zip(w,W))-B*V[i]*V[j]>0
    fourth=A*sum(a*sum(components(x)[:2]) for a,x in zip(w,W))-B*components(V)[0]
    charge=sum(comb(4,k)*eighth(rows(k)) for k in range(1,5))
    if verbose:
        print('mass, trace, fourth upper, conditional HS',*[float(z.b) for z in (s,components(V)[0],fourth,matrix)])
    return fourth,matrix,charge

def coeff(i,j,p,r,hit):
    seq=[]
    for k in range(1,5):
        def u(t):return (mu(t)**2*sig(k,j)/sqrt(R(q[i])))**t
        seq.append((u(p),u(2*p)))
    return dual(seq,r,hit)**(1/R(p))
def addenda(r,hit,verbose=False):
    det=max(abs(sum(c[i]*(alpha[i]**k-(alpha[i-1]*alpha[(i+1)%3])**k) for i in J)).b for k in range(1,5))
    initial=det*sqrt(R(8)/prod(q))
    drift=cross=pair=R(0)
    for i in J:
        j,l=i-1,(i+1)%3
        w=R(q[j]*q[l])
        t=max(abs(D(i,k)).b for k in range(1,5))
        drift+=t*4*h*min((cubic(i,p)*mu(s)**2/sqrt(w)).b for p,s in ((8,8),(12,6)))
        for u,v in ((j,l),(l,j)):
            cross+=c[i]*4*h*min((cubic(u%3,p)*coeff(i,v,s,r,hit)).b for p,s in ((8,8),(12,6)))
        pair+=c[i]*(4*h)**2*cubic(j%3,12)*cubic(l,12)*mu(12)/sqrt(R(q[i]))
    if verbose:
        print('initial, drift, cross, pair',*[float(z.b) for z in (initial,drift,cross,pair)])
    return initial+drift+cross+pair

def price(verbose=True):
    rows=[]
    for y,i,t in [(5,235,2.4),(5.2,245,2.3),(5.4,250,2.2),(5.5,255,2.1),
                  (5.6,265,2.2),(5.7,275,1.9),(5.8,285,1.7),(5.9,295,1.4)]:
        r,hit=gate(str(y),i,str(t),False)
        hit=4*hit
        f,m,w=regular(r,verbose)
        eps=sqrt(hit*w)
        tail=addenda(r,hit,verbose)
        A=(sqrt(sqrt(f+eps))+tail)**2
        B=(sqrt(m+sqrt(eps))+tail)**2
        if verbose:
            print('r,hit,edge L4^2, matrix HS',*[float(z.b) for z in (r,hit,A,B)])
        rows.append((A.b,B.b))
    a,b=map(min,zip(*rows))
    whole=(1+sqrt(R(2)))*sqrt(a*a+b*b)/8
    if verbose:
        print('best edge, conditional HS, total window',*[float(z.b) for z in (a,b,whole)])
    return whole.b
if __name__=='__main__':price()
