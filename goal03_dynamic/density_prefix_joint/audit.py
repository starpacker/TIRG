"""Cross checks by one-dimensional Hermite multiplication and cubic discriminants."""
from moments import *
import price as p
from runpy import run_path
def he(X,Y):
    r=Counter()
    for i,x in X.items():
        for j,y in Y.items():
            for a in range(min(i,j)+1):
                r[i+j-2*a]+=x*y*comb(i,a)*comb(j,a)*fac(a)
    return r
def verify():
    X={2:F(3,11),4:F(1,17)}
    D={d:[{0:x*x}]*(d+1)for d,x in X.items()}
    H2=he(X,X);H3=he(H2,X)
    approx=split(D)
    for i,v in enumerate(approx):
        assert 0<=v-H2[i]**2*fac(i)<F('1e-15')
    assert 0<=sixth(D,approx)-sum(fac(i)*x*x for i,x in H3.items())<F('1e-12')
    raw,_=run_path(str(here.parent/'density_multiplier_t'/'size.py'))['raw']()
    vals=read('density_multiplier_t/inputs')['degree']
    assert all(0<=F(x)-raw[1,int(i)]<F('1e-24') for i,x in vals.items())
    m=F(read('density_prefix/flux')['mean'])
    # r solves the convex quartic in |xi|. Remaining cubic has one negative
    # real root and no positive root iff its discriminant is negative.
    y=p.slope;d=p.d;e=p.e
    def margin(t,h,pos):
        eta=p.split(pos)
        A=y*t*(1+eta)/(y-t)
        B=A/(4*eta)
        C=h-m*A-max(0,B-p.v)**2/(4*p.k)
        assert C>0
        return 18*e*d*A*C+4*d**3*C+27*e*e*C*C-d*d*A*A-4*e*A**3
    pad=p.c*(p.L+p.M)**2/(4*p.step**2)
    edges=[margin(1+p.c*p.M,p.M+(1-p.c*p.M)*p.L,F(2))]
    for i in range(p.step+1):
        pos=F(i,p.step)
        w=(p.L+p.M)*pos
        edges.append(margin(2*p.c*w,p.c*(w*w+p.L*p.L)-pad,pos))
    assert min(edges)>0
    print('discriminants',len(edges),float(min(edges)))
    heat=run_path(str(here.parent/'density_prefix_cut'/'audit.py'))['heat']
    x=heat(float(p.a),float(p.L),float(p.T))
    y=float(p.baseline(p.a,p.L,p.T))
    print('terminal normal integral, upper:',x,y)
    assert 0<x<y
if __name__=='__main__':verify()
