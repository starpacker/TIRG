"""Rational checks of both sign labels and a bounded posterior perturbation."""
from intervals import F,e,rates
from itertools import product
def sign_identity():
    r=0
    for g,j,m,n in product(rates.values(),range(-24,25),(-e,F(0),e),(-e,F(0),e)):
        w=F(j,48)
        x=F(1,20)
        wp=w+F(1,13)
        ell={-1:F(37,41),1:F(19,17)}
        delta=n-m
        before=after=K=F(0)
        d=16*g-4*max(F(0),1+abs(w)+e-2*g)
        for s in (-1,1):
            c=1+s*w
            t=max(1-w*w,c+e-g)
            a=t-1+w*w
            b=t-g
            assert abs(c+m-t)<=g and t+abs(c+m-t)<=1+abs(w)+e and b>0
            U=wp-w-(1-w*w)*x
            R=ell[s]-1-s*x
            assert 1+s*wp+n==t*ell[s]+(c+m-t)+s*(U-a*x)-t*R+delta
            rem=s*(U-a*x)-b*R
            before+=rem**2/d
            after+=(rem+delta)**2/d
            K+=2*b*(ell[s]-1)/d
        assert d>=F(57,20)
        assert after==before-K*delta+2*delta**2/d
        r+=1
    print('signed numerator, low/high cap, shared denominator, square identity',r)
def centering():
    # Terminal mark centered on an asymmetric flag at a fixed visible proposal.
    samples=[(F(z,5),f,1+(z+15)*(f+1)) for f,z in product((0,1),range(-15,16))]
    assert all(p>0 for _,_,p in samples)
    event=[(x,f,p) for x,f,p in samples if abs(x)<=F(5,2)]
    centers=[sum(x*p for x,j,p in event if j==f)/sum(p for x,j,p in event if j==f) for f in (0,1)]
    marks=[(x,f,p,x-centers[f] if abs(x)<=F(5,2) else F(0)) for x,f,p in samples]
    assert all(sum(p*r for x,j,p,r in marks if j==f)==0 for f in (0,1))
    assert sum(p*r*x for x,f,p,r in marks)==sum(p*r*r for x,f,p,r in marks)
    print('asymmetric binary flag, retained score orthogonality and support PASS')
if __name__=='__main__':
    assert __debug__
    sign_identity()
    centering()
