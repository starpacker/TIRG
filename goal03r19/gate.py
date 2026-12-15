"""Partial bound for a signed MH-gate term under the passive reference.
All quantities used in the bounds are rational. No observations are sampled.
"""
from fractions import Fraction as F
from math import prod,isqrt

h=F(".001")
k=(10,19,46)
q=[a+F("1.67") for a in k]
r=[1-h*a for a in q]
a=[x-h*h*y*y/2 for x,y in zip(r,q)]
b=[prod(a)/x for x in a]
indices=range(3)
terms=[a[i]**4-b[i]**4 for i in indices]
original=list(map(F,("-.115","-.195","-.92")))
trial=original.copy()
trial[0]=-sum(trial[i]*terms[i] for i in (1,2))/terms[0]
assert sum(trial[i]*terms[i] for i in indices)==0
tau2=F(1,24*prod(k))


def root(x):
    return F(isqrt(int(x*10**32))+1,10**16)


def components(w,n):
    u=[x*z**n for x,z in zip(w,a)]
    v=[x*z**n for x,z in zip(w,b)]
    C=Cstar=D=W=F()
    for i in indices:
        j,l=(i+1)%3,(i+2)%3
        C+=(u[i]*(r[i]-1)-v[i]*(r[j]*r[l]-1))/h
        Cstar+=(u[i]*(a[i]-1)-v[i]*(b[i]-1))/h
        D+=u[i]*q[i]**2*r[i]-v[i]*(q[j]**2+q[l]**2)*r[j]*r[l]
        lin=(u[i]*q[i]**2-v[j]*(q[i]**2+q[l]**2/2)*r[l]
             -v[l]*(q[i]**2+q[j]**2/2)*r[j])
        pair=-v[i]*(q[j]**2+q[l]**2)/2
        W+=lin**2*2*h*k[i]+pair**2*4*h*h*k[j]*k[l]
    return C,Cstar,D,W


def run():
    for w in [original,trial]:
        s=sum(w[i]*terms[i] for i in indices)/(4*h)
        print("w",*[float(x) for x in w],"stationary monomial coefficient",float(s))
        total=F()
        noise=F()
        for n in range(4):
            C,Cs,D,W=components(w,n)
            drift=max(abs(Cs),abs(C-h*D/2-Cs))*root(tau2)
            gate=h*root((D*D+2*W)*tau2)/2
            total+=(drift+gate)/4
            noise+=h*h*W*tau2/64
            print("remaining",n,"C,C*,hD,h sqrt(W),residual,gate",
                  *[float(x) for x in [C,Cs,h*D,h*root(W),drift,gate]])
        total += root(noise)
        print("martingale part",float(root(noise)))
        print("average L2 cost, parity-weighted for .468 and .503",
              *[float(t*total) for t in (1,F(".468"),F(".503"))])
    assert total*F(".468") < F(".000616") and total*F(".503") < F(".000662")
    return total


if __name__=="__main__":
    run()
