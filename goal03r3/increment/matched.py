"""Signed cancellation in the exact four-step observable second moment."""
from bound import *
from math import comb
iv.dps=44
even=R('.229')
rates=[R('.975')*(R(x)+R('1.67')) for x in q]
a=[1-h*x for x in rates]
b=[a[i-1]*a[(i+1)%3] for i in J]
@lru_cache(None)
def active(p):
    # Complex mode of a real quadratic. Only even cumulants survive.
    def moment(r):
        if r==0:return R(1)
        return sum(comb(r-1,k-1)*fact(k-1)*2**(k-1)*R(123)/2*R('.02')**k*moment(r-k) for k in range(2,r+1,2))
    assert p in (4,6,8,12)
    t=iv.exp(R('2.172'))*moment(p)*2**p/comb(p,p//2)
    return min(t**(R(1)/p),fnorm(0,p)).b
def v(id,p):
    t,i=id
    if t=='x':return xnorm(i,p)
    if t=='g':return gnorm(i,p)
    if t=='f':return active(p)
    if t=='z':return R(fact(p//2))**(R(1)/p)
    raise ValueError(t)
@lru_cache(None)
def nm(*terms):
    # Expand B=-G+F before using the global sign in each squared term.
    for k,(t,i) in enumerate(terms):
        if t=='B':return sum(nm(*terms[:k],(s,i),*terms[k+1:]) for s in ('g','f'))
    def prodnorm(p):return prod(v(x,p*len(terms)) for x in terms)
    return sqrt(prodnorm(2)**2+even*prodnorm(4)**2)
@lru_cache(None)
def dirichlet(i):
    # Passive Dirichlet energy of the squared modulus.
    r=2*xnorm(i,4)*gnorm(i,4)+h*gnorm(i,4)**2+2
    return ((h*r)**2+4*h*(xnorm(i,2)+h*gnorm(i,2))**2+4*h*h)/2
def cov(j,k,lag):
    w=q[j]*q[k]
    mean=min(R(2)/w,1/R(w)+lag*sqrt(dirichlet(j)*dirichlet(k))).b
    def paired(i):return R('7.5')+R('16.5')/n[i]
    rms=(paired(j)*paired(k))**R('.25')/w
    if lag==0:rms=min(rms,sqrt(R('7.5'))/w).b
    return sqrt(mean+even*rms)
def choose(i,l,work):
    assert 0<=l<=4 and (l<4 or not work)
    r=max(0,3-l)
    j,k=(i+1)%3,(i+2)%3
    A,B,C=c[i]*a[i]**r,c[j]*b[j]**r,c[k]*b[k]**r
    extra=(('B',i),) if work else ()
    step=h/2 if work else (h if l<4 else R(0))
    def xy(j,k,L):
        if work:return nm(*extra,('x',j),('x',k))
        return cov(j,k,L)
    def drift(j,k):
        return nm(*extra,('x',j),('B',k))
    def mixed(j,k):
        return xy(j,k,l)+step*drift(j,k)
    def matched(j,k):
        # exact passive forward and backward innovation difference
        y=nm(*extra,('x',j),('f',k))
        if l==0:return step*drift(j,k)
        x=nm(*extra,('x',j),('g',k))
        z=nm(*extra,('x',j),('z',k))
        return sqrt(2*h*l)*z+max(h/2,h-step,step)*x+step*y
    def price(t,u):
        return abs(A-t-u)*xy(j,k,0)+abs(B-t)*mixed(j,k)+abs(C-u)*mixed(k,j)+abs(t)*matched(j,k)+abs(u)*matched(k,j)
    t=min(A,B)
    u=min(A,C)
    return min(x.b for x in (price(0,0),price(A,0),price(0,A),price(t,min(C,A-t)),price(min(B,A-u),u)))
def pieces2(verbose=False):
    var=R(0)
    for l in range(4):
        lin=h*sum(choose(i,l,False)**2 for i in J)
        move=h**2/2*sum(choose(i,l,True) for i in J)**2
        quad=2*h*h*sum((c[i]*b[i]**(3-l)*nm(('x',i)))**2 for i in J)
        if verbose:print('step, srms linear, drift, quadratic',l,*[float(sqrt(x).b) for x in (lin,move,quad)])
        var+=(lin+move+quad)/4
    noise=prod(nu)
    for i in J:
        j,k=(i+1)%3,(i+2)%3
        noise+=nu[i]*cov(j,k,4)**2+nu[j]*nu[k]*nm(('x',i))**2
    noise*=sum(c)**2/2
    return sqrt(var),noise
def last(d4,g4,verbose=False):
    m,v=pieces2(verbose)
    _,_,d,g=fixed()
    r=sum(x*num(y) for x,y in zip(d,d4))+sum(x*num(y) for x,y in zip(g,g4))
    if verbose:print('martingale, noise, drift',*[float(x.b) for x in (m,v,r)])
    return (m+r)**2+v+R('.000011556')
if __name__=='__main__':
    print('active mode norms',*[float(active(i)) for i in (4,6,8,12)])
    print(last(['.474314','.455066','.435090'],['.549428','.549526','.550011'],True))
