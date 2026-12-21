"""Independent identities for the conditional projection and adapted clock."""
from estimate import *
from math import comb
def ex(f):
    # exact Gaussian quadrature on degree <=4 by integer interpolation
    a=interpolate(lambda y:f(y+b))
    return a[0]+a[2]/m+3*a[4]/m**2
def run():
    r,v,z=weights(0)
    assert ex(lambda x:conditional(x,1,0,r))==0
    allpairs=Counter()
    for i in K:
        for j in K:allpairs[add(i,j)]+=1/(q[i]*q[j])
    for i in count:
        # Full unconditioned Hermite contraction, including zero momentum legs.
        full=(m-1-(b*b+V)/2+p(i,neg(i)))**2/q[i]
        full+=2*sum((g(i,l,j)-b/2+p(neg(i),l,j))**2/(q[l]*q[j])
                    for l in K if (j:=sub(i,l)) in q)
        full+=sum(allpairs[sub(i,l)]/q[l]for l in K)/6
        c0,c1,c2,d=z[i]
        def cond(x):
            u=m-1+2*(x-b)*J[i]+2*pv(x,i)-(x*x+v)/2
            return u**2/r[i]+c0+c1*x+c2*x*x+d
        assert ex(cond)==full
    # Compare each weighted clock against its positive geometric series.
    worst=0
    for beta in (1,2):
        for t in (-1,0,1,2,4,8):
            for i in count:
                lam=(beta*weight(i)-(beta-1)*q[i])/(q[i]+t)
                for rank,h in enumerate(clock(lam),1):
                    j=0
                    z0=R(0)
                    left=rr(lam)
                    term=R(1)/(rank+1)
                    while term>R('1.e-32'):
                        z0+=term
                        term*=((1-left)*(j+2))/(rank+j+2)
                        j+=1
                    assert z0<h and h<z0+term/left
                    worst=max(worst,j)
    print('Exact zero mean and nine full/conditional shell contractions agree.')
    print('All 324 adapted clocks enclosed. Maximum series length',worst)
if __name__=='__main__':
    assert __debug__
    run()
