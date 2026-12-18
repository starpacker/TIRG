"""No cumulative expansion coordinate. Positive per-step approximants and joint error."""
from intervals import grid,levels,R,F,iv,rr,root,active,large,passive
import sys
def check():
    assert __debug__
    passive()
    from new import radial
    t=480
    k=1558*t
    p=radial.excess(k)/(R(t)/64-R(k)/100000)
    assert 0<p<iv.exp(-1099)
    print('single passive step A>7.5, negative log lower',(-iv.log(p)).a)
    k=1558*16
    p=radial.excess(k)/(R(16)/64-R(k)/100000)
    assert 0<p<iv.exp(-125)
    print('single passive step A>.25, negative log lower',(-iv.log(p)).a)
    c=active()
    T=large()+iv.exp(-122)
    iv.dps=125
    for a,t,v,n,r in [('7.5',330,1099,210,'3.7'),('.25',14,125,35,'8.5')]:
        h=iv.exp(-R(c[t])/1000)
        assert R(a)>=R(t)/64
        k=R(v)-iv.log(64)
        assert k>t
        u=iv.exp(-(iv.sqrt(k)-iv.sqrt(t))**2)
        r=R(r)
        one=2*iv.exp((r*r-1)*R(a))/r**(n+1)
        # Either polynomial is nonnegative after the indicated sign/clip rule.
        # max(T_odd,0) only decreases absolute error; even is already positive.
        e=h+u+64*one*(1+one)**63
        print('a, degree, hit, big action, local error, film L1',a,n,*[float(z.b) for z in (h,u,one,e)])
        if n%2==0:
            y=(122+iv.exp(122))*e
            print('two-sided log lower and upper cost',y.b,(T+y).b)
            assert e<R('1.1e-72') and y<R('1.1e-19') and T+y<R('1.8e-16')
        else:
            print('one-sided log upper cost',(T+123*e).b)
            assert e<R('5e-22') and T+123*e<R('1.8e-16')
if __name__=='__main__':check()
