"""No trajectories. Exact binary histories, a Gaussian integral, and the real kernel."""
from fractions import Fraction as Q
from itertools import product
from mpmath import mp

def finite():
    # Signs U=+/-. Each step reveals one reference bit, an orthogonal sign bit,
    # and a flag whose law depends on U and the sign bit. Reference ignores
    # the last two bits when computing its orientation posterior.
    def pm(x):return ((1+x)/2,(1-x)/2)
    def upd(r,a,b):
        p,q=pm(r)
        return (p*a-q*b)/(p*a+q*b)
    one=Q(1)
    g=Q(1,5)
    k=Q(1,7)
    L=Q(1,10)
    prior=Q(1,3)
    reference=Q(-1,6)
    def visit(n,r,t,M,W):
        if n==0:return M*(r-t)*W,M*M
        q={}
        for v in (-1,1):
            q[v]=upd(t,pm(v*g)[0],pm(-v*g)[0])
        u=Q(0);e=Q(0);center=Q(0);drift=Q(0);increment=Q(0);base=Q(0)
        ideal=[]
        for a in (1,-1):
            ideal.append(sum(pm(a*v*g)[0]*q[v] for v in (-1,1)))
        A=(ideal[0]-ideal[1])/2
        assert sum(x*y for x,y in zip(ideal,pm(t)))==t
        for v in (1,-1):
            a=pm(v*(g+Q(1,11)))[0]
            b=pm(v*(-g+Q(1,13)))[0]
            s=upd(r,a,b)
            prob=pm(r)[0]*a+pm(r)[1]*b
            base+=prob*(s-q[v])
            score=Q(0)
            for sign,flag in product((-1,1),repeat=2):
                p=pm(sign*k)[0]*pm(flag*(Q(1,9)+sign*Q(1,13)))[0]
                h=pm(-sign*k)[0]*pm(flag*(-Q(1,6)+sign*Q(1,15)))[0]
                rn=upd(s,p,h)
                weight=pm(s)[0]*p+pm(s)[1]*h
                y=sign-s*k
                score+=weight*y*(rn-q[v])
                center+=prob*weight*y
                drift+=prob*weight*(rn-q[v])
                increment+=prob*weight*L*y*(rn-q[v])
                pair,second=visit(n-1,rn,q[v],M+L*y,W/(1-A))
                u+=prob*weight*pair
                e+=prob*weight*second
            assert score==k*(1-s*s)
        assert base==drift and center==0
        avg=sum(pm(r)[i]*ideal[i] for i in range(2))
        D=r-drift-avg
        assert drift==(1-A)*(r-t)-D
        if n==1:assert u==W*(M*((1-A)*(r-t)-D)+increment)/(1-A)
        return u,e
    pair,second=visit(3,prior,reference,Q(0),one)
    assert pair>0 and second<=3*L*L
    print('binary model: exact checks, displayed final pairing and second',float(pair),float(second))

def gaussian():
    mp.dps=54
    sig=mp.mpf('.4')
    B=mp.mpf('.65')
    t=mp.tanh(B)
    def integral(f):
        return mp.quad(lambda x: f(x)*mp.exp(-x*x/2)/mp.sqrt(2*mp.pi), [-mp.inf,0,mp.inf])
    def mean(u):
        return integral(lambda x:mp.tanh(B+u*sig*sig+sig*x))
    plus,minus=mean(1),mean(-1)
    err=abs((1+t)*plus/2+(1-t)*minus/2-t)
    assert err<mp.mpf('1e-48') and 0<(plus-minus)/2<=sig**2
    z=mp.sqrt(mp.mpf('.0006'))
    p=mp.quad(lambda u: mp.exp(-u*u/2)*max(-2,min(2,u+z))/mp.sqrt(2*mp.pi),
              [-mp.inf,-2-z,2-z,mp.inf])
    assert mp.mpf('.95')<p/z<1
    print('Gaussian posterior error, clipped ratio',mp.nstr(err,6),mp.nstr(p/z,20))
if __name__=='__main__':
    import sys
    finite()
    gaussian()
    if '--kernel' in sys.argv:
        import hidden,orthogonal
        rng=hidden.np.random.default_rng(144934077016)
        clean,fn=hidden.prepare()
        try:
            for s in (1,2,4):hidden.checks(hidden.node(rng,96)*s,fn)
        finally:clean()
        orthogonal.pilot()
