"""Independent deterministic test of the split and uniform-strike Gaussian price."""
from envelope import F,sys,R,iv,rr,put,excess,rate,root,design
import numpy as np
from positive import cost,hinges,lines,Q
from scipy.special import ndtr
from scipy.integrate import quad
import itertools
def finite():
    sys.path.insert(0,str(root/'fold'))
    import exact
    den=6*408**64*10**5
    for arm in ('A','B'):
        def law(sign):
            K,_=exact.chain(sign)
            u=exact.one@exact.power(K,48)
            P=exact.power(K,4)
            c=exact.read(arm)
            def pr(y):
                z=u*c[:,y[0]]
                for j in y[1:]:z=(z@P)*c[:,j]
                return sum(z)
            return {y:pr(y) for y in itertools.product(range(3),repeat=5)}
        r,p=law(0),law(1)
        assert sum(p.values())==sum(r.values())==den
        assert all(r[y]==r[y[::-1]] for y in r)
        H=lambda v:sum(max(p[y]-v*p[y[::-1]],0) for y in p)
        for k in (1000001,1000100,1004000,1020000,1200000):
            v=F(k,10**6)
            best=None
            for z in (1,v,(1+v)/2,F(99,100),F(103,100)):
                a=sum(max(p[y]-z*r[y],0) for y in p)
                b=sum(max(z*r[y]-v*p[y[::-1]],0) for y in p)
                assert a+b>=H(v)
                if best is None or a+b<best:best=a+b
            print('exact',arm,float(v),float(H(v)/den),float(best/den))
def gaussian():
    # X=exp(N(-l,2l)). Direct integral of a smoothed payoff in normal units.
    def price(x,z,h,l,sign):
        a,b=z*(1-h),z*(1+h)
        def f(t):
            u=x*np.exp(t*(2*l)**.5-l)
            v=max(u-z,0) if u>=b or u<=a else (u-a)**2/(2*(b-a))
            if sign<0:v+=z-u
            return np.exp(-t*t/2)*v/np.sqrt(2*np.pi)
        nodes=[(np.log(k/x)+l)/(2*l)**.5 for k in (a,b)]
        return quad(f,-15,15,epsabs=1e-14,points=nodes)[0]
    for i,z,t,h,u,r in list(design())[::4]:
        z=F(round(z*100),100)
        w=np.array([100,165,300,1000],dtype=np.int64)
        m=np.array([8500,1221,270,9],dtype=np.int64)
        e=np.array([.01,-.02,.14,.08])
        N=F('.026')
        assert np.average(e**2,weights=m)<float(N*N)
        P=cost(z,h,t/4,w,m,N)[0]
        p=np.average([price(x,float(z),float(h),float(t/4),1) for x in w/100+e],weights=m)
        B=put(F(i,100),z,r,u)-rate(z,r)*excess(u)
        b=price(np.exp(i/100),float(z),float(r),float(u),-1)
        assert 0<p<float(P) and 0<b<float(B)
        # Exhaustively verify integer hull against all unpruned endpoints for these prices.
        U,V=lines(t/4)
        for a in (F('.29'),F('.39'),F('.84')):
            from math import ceil
            H=hinges(t/4,a)
            for j in (-4,0,4):
                k=z*(1+h*F(j,4))
                for y in w:
                    score=F(int(y),100)
                    got=max(int(x)*score+int(c)*k for x,c in H)
                    full=max(x*score+(ceil(F(x*x,4*Q)/a)-v)*k for x,v in zip(U,V))
                    assert full==got
        print('Gaussian',i,p,float(P),b,float(B))
if __name__=='__main__':
    finite()
    gaussian()
