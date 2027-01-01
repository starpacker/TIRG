"""B ring: two and three frames at the original clip, with a time-resolved projection bound."""
from fractions import Fraction as F
from math import factorial
from b_clip2 import (d, dlo, dhi, D, b, m, h, U, noise, tol, check, J, X, Poly, memory,
                     poly, sqrt_upper, upper, lower, em, positive, bernstein, circle_mean)

err = F(".0012")
bias2 = F(".000147")
floor = F(".073888")-err*dhi
ceiling = F(".073888")+err*dhi
q = F(".028")


def verify_projection():
    # (m/dlo)^(m/(dlo-m)) <= 1/2 by raising to 33.
    check(m/(dlo-m)==F(40,33) and (m/dlo)**40*2**33<=1, "maximum")
    check(floor>0 and D>0, "sign")
    projection = (err*sqrt_upper(dhi/((1-err)*floor))
                  +sqrt_upper((D**2+b**2)*ceiling/(dlo*(1-err)))/(2*D))
    check(projection**2<q, "slow projection")
    print("projection_squared_le",upper(projection**2),"q",q)


def hmem(t):
    return q*memory(t,0)+(1-q)*memory(t,3*m)


def term(t,s):
    a = D*t*(s-m)
    kernel = sum((-a)**k/(factorial(k)*(k+1)) for k in range(27))
    return sqrt_upper(D**2+b**2)*t*em(m*D*t,26)*kernel


def certify(v, bound, p, goal):
    check(0<=2*v<1 and (D**2+b**2)*(2*h*dhi)**2<=36, "phase")
    check(2*7*F(6**41,factorial(41))<tol, "Taylor")
    e1,R1,S1,_ = poly(h)
    e2,R2,S2,_ = poly(2*h)
    H=hmem(2*h)+2*v*hmem(h)
    r=e2-2*v*e1
    A=R2-2*v*R1+tol+H*(J-2*d)
    B=S2-2*v*S1+tol+H*d*d
    C,ratio=F(".458661"),F(".19843")
    den=1-2*ratio*X+ratio**2
    num=C*(1-ratio**2)+F(".000007")*den
    print("v",v,"Bernstein_depths",*(positive(bernstein(f)) for f in
          (B,(p-A)*den-B*num,bound-r-tol,bound+r-tol)))
    raw=circle_mean(p)+v*v*(U+noise)
    G2=sum((term(2*h,s)+2*v*term(h,s))**2 for s in (dlo,dhi))/2
    factor=bound*sqrt_upper(U)+sqrt_upper(ceiling*G2)
    loss=2*sqrt_upper(bias2)*factor+bias2*(em(2*m*D*h,26)+2*v*em(m*D*h,26))
    check(raw+loss < -goal, "endpoint sign")
    print("  uncut_le",upper(raw),"clip_cost_le",upper(loss),"cut_le",upper(raw+loss))
    V=(2*(1+v))**2*((2+2*v)**2/m+noise*(2+4*v*v))
    print("  delta",str(goal),"V_le",upper(V),"one_site_rate_ge",lower(2*goal/(h*(2*(1+v))**2),12),
          "unrestricted_density_ge",lower(goal**2/(2*V*h),15))


if __name__=="__main__":
    verify_projection()
    certify(F(0),F(".042"),Poly("-.0111536456 -.0089807602 .0072941663 .0132460485 .0091053673 "
                               ".0039928003 .0014709431 .0007561483 .0002866416".split()),F(".0006"))
    certify(F(".09"),F(".068"),Poly("-.0156521912 -.0214479050 -.0021781245 .0088135798 .0073953650 "
                                   ".0033912387 .0012489210 .0006281124 .0002358458".split()),F(".0047"))
