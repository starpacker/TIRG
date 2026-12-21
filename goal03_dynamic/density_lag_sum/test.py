"""Test all schedule/mask combinations by freezing fields and integrating the OU rate identity."""
from rest import *
def first(N,p,early,j):
    # Scalar density with no transfer from x to y, before time ordering.
    x=p+N.u
    w=0.
    for b in range(early[j][1],p+1):
        y=[(k,t)for k,t in early if t<=b]
        left=sum(f.q(k)*(b-t)for k,t in y)
        slope=sum(f.q(k)for k,t in y)
        w+=f.h*np.exp(-f.h*left)*int_exp(f.h*slope,x-p if b==p else 1.)
    return w
def audit(N,p,early,j,m):
    rem=[(k,t)for a,(k,t)in enumerate(early)if j!=a]
    C=[(k,t) for a,(k,t)in enumerate(rem)if m>>a&1]
    # The synthetic rate only checks the time integrals. It need not be a word's rate.
    q0=131.31
    def rate(items):
        qs=list(C)
        value=q0
        for k,t in items:
            if (k,t) in qs:value+=f.q(k);qs.remove((k,t))
            else:value-=f.q(k)
        return np.array([value])
    lam=rate(rem)
    end=moment(p,early,j,m,lam,p+N.u)[0]
    lag=Rule(N,3)
    arrival=0
    for k,W in enumerate(lag.integrate(p,early,j,m)):
        arrival+=(N.w*np.exp(-f.h*(lam-f.q(early[j][0]))*(k+N.u)))@W
    defect=np.max(abs((N.w*end-arrival)@np.vander(N.u,5)))
    target=N.w*(first(N,p,early,j)-end)
    actual=np.zeros(N.n)
    for k in range(4):
        for a,v in enumerate(N.u):
            if not rem and k==p-early[j][1]:
                y=v+(1-v)*N.u
                L=legendre.legvander(2*y-1,N.n-1)@N.inv
                wt=(1-v)*N.w[:,None]*L
                x=p+y
            else:wt=np.diag(N.w);x=p+N.u
            g=common(p,early,j,m,lam,x,np.array([k+v]))
            actual+=N.w[a]*lam*(g[0,0]@wt)
    for A,V,k,y in each(early,p):
        if early[j]not in A or (y is not None and early[j][1]>y):continue
        # Simultaneous duplicate roots can be consumed with either label. Match
        # exactly the # creations in V. Distinct arrival times cannot be swapped.
        bits=0
        cs=list(C)
        for b,x in enumerate(V):
            if x in cs:bits|=1<<b;cs.remove(x)
        w=weight(N,rate(V),bits,p,A,V,k,y)
        actual+=float(rate(V)[0])*(N.w@w[0])
    err=np.max(abs((actual-target)@np.vander(N.u,5)))
    return defect,err
def compare():
    N=f.Nodes(10);cases=set()
    for _,_,p,early,*_ in itineraries():
        for j in range(len(early)):
            for m in range(1<<(len(early)-1)):cases.add((p,early,j,m))
    dif=np.array([audit(N,*x)for x in sorted(cases)])
    print(len(cases),dif.max(axis=0))
    assert np.max(dif)<1e-12
if __name__=='__main__':compare()
