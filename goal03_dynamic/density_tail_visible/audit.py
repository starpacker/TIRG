"""Independent float diagnosis of the dual and all original posterior kernels."""
from charge_ball import *
from math import exp,tanh,sqrt,pi,atanh
from scipy.integrate import quad
from scipy.optimize import brentq
def kernel(r,t):
    a=atanh(r)
    def curve(z):
        y=t*(t+z)
        fee=2*((1-r*tanh(y))*(y-a)-tanh(y)+r)/(1-r)
        return 62.5*exp(-z*z/2)*(1+exp(-2*y))*fee/sqrt(2*pi)
    lower=a/t-t
    return quad(curve,lower,16,epsabs=1.e-13,epsrel=1.e-12)[0]
def exact(s,m,e,k,j,l):
    if s==0:return 0
    a=s*l/(l-s)
    def point(w):
        x=sqrt(m+w)
        g=3*e*w*w*x
        return x,(g/(2*k))**(1/3),sqrt(2*g/(3*j)),g
    def test(w):
        x,y,z,g=point(w)
        return g-a*(x+y+z)
    w=brentq(test,0,1.e5)
    x,y,z,_=point(w)
    return a*(x+y+z)**2-e*w**3-k*y**4-j*z**3
def run():
    rows=load('density_tail_visible/checked')
    for v in cases:
        r,J,p,q,d,t,e,k,j,l,C=map(float,v)
        m=float(load('density_prefix/flux')['mean'])+d
        row=rows[v[0]]
        last=F();gap=1.;error=0.
        for a,b,w in row['slopes']:
            assert F(a)==last and F(a)<F(b)
            last=F(b)
            t=float(F(w));g=kernel(r,t)
            error=max(error,abs(g-float(heat(F(v[0]),F(w)))))
            for s in (float(F(a)),float(F(b))):
                gap=min(gap,C+s*125*t*t-g-exact(s,m,e,k,j,l))
        print(v[0],len(row['slopes']),gap,error)
        assert gap>0 and gap>=float(row['min_slack'])-1.e-11 and last==1 and error<1.e-10
if __name__=='__main__':run()
