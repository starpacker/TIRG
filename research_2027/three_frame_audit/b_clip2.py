"""Original B clip-2 diagnostic. Proof and inputs in B_CLIP2_ZH.md.
Requires the separate certificates b_static, b_mode and b_bias.
"""
from fractions import Fraction as F
from math import factorial
from finite_lag import check, em
from clip2 import upper, lower, sqrt_upper
from b_lag import Poly, X, J, U, h, noise, m, D, b, u, bernstein, positive, circle_mean


d = F("2.36")-F(".9")*X
v = F(".09")
tol = F(1,10**10)
err = F(".006")
bias2 = F(".00020")
q = F(".12")
dlo, dhi = F("1.46"), F("3.26")
C1hi = F(".0911")
amp = 2*(1+v)


def memory(t,g):
    # Integral s exp(-D*t*(d-g)*s), with a uniform absolute Taylor error.
    a = D*t*(d-g)
    check(D*t*max(abs(dlo-g),abs(dhi-g))<=5,"real argument")
    check(F(243*5**33,factorial(33))<tol,"real Taylor")
    value = Poly(0)
    for n in range(32,-1,-1):
        value = F(1,factorial(n)*(n+2))-a*value
    return (value+tol)*((D**2+b**2)*t**2*em(D*g*t,26))


def poly(t):
    re, im = -D*t, b*t
    x, y = Poly(1), Poly(0)
    for n in range(40, 0, -1):
        x, y = 1+d*(x*re-y*im)*F(1,n), d*(x*im+y*re)*F(1,n)
    R = x*re-y*im
    S = x-d*R
    H = q*memory(t,0)+(1-q)*memory(t,3*m)
    return x, R, S, H


def cross(s):
    def term(t):
        a = D*t*(s-m)
        kernel = sum((-a)**k/(factorial(k)*(k+1)) for k in range(27))
        return sqrt_upper(D**2+b**2)*t*em(m*D*t,26)*kernel
    return term(2*h)+2*v*term(h)


def main():
    check((D**2+b**2)*(2*h*dhi)**2 <= 36, "complex argument")
    check(2*7*F(6**41,factorial(41)) < tol, "complex Taylor")
    check(d==Poly(["2.36","-.9"]) and J-d==Poly(".073888")+Poly([0,0]),"force")
    rmin,rmax=F(".073888")-err*dhi,F(".073888")+err*dhi
    check(rmin>0 and err**2*dhi <= q*(1-err)*rmin, "initial projection")
    check((D**2+b**2)*rmax <= q*(1-err)*D**2*dlo, "driven projection")
    print("residual_interval",lower(rmin),upper(rmax),"slow_fraction_le",upper(q))

    e1,R1,S1,H1=poly(h)
    e2,R2,S2,H2=poly(2*h)
    R,S,H=R2-2*v*R1,S2-2*v*S1,H2+2*v*H1
    c0,c1=F(".5141"),F(".04")
    M=c0+c1*X
    p=Poly("-.2309241124 -.1195436529 -.0408019442 -.0069493480 .0010978814 "
           ".0011066689 .0004103121 .0001494431 .0000458217".split())
    numerator=R*J+S+H*(J-d)*(J-d)-M+tol*(J+1)
    L=F(".068")
    real=e2-2*v*e1
    print("Bernstein_depths",*(positive(bernstein(t)) for t in
          (M-S-H*d*d-tol, J*p-numerator, L-real-tol,L+real-tol)))
    raw=circle_mean(p)+c0*U+c1*C1hi+v*v*(U+noise)
    print("raw_le",upper(raw),"real_multiplier_le",upper(L))

    Glo,Ghi=cross(dlo),cross(dhi)
    A=L*sqrt_upper(U)+sqrt_upper(rmax*(Glo**2+Ghi**2)/2)
    double=em(2*m*D*h,26)+2*v*em(m*D*h,26)
    loss=2*sqrt_upper(bias2)*A+bias2*double
    goal=F(".0016")
    print("G_at_d_min_le",upper(Glo),"G_at_d_max_le",upper(Ghi),
          "cross_factor_le",upper(A))
    print("clip_loss_le",upper(loss),"cut_le",upper(raw+loss))
    check(raw+loss < -goal, "original B")
    V=amp**2*((2+2*v)**2/m+noise*(2+4*v*v))
    print("delta",str(goal),"V_le",upper(V),"one_site_rate_ge",lower(2*goal/(h*amp**2),12),
          "unrestricted_density_ge",lower(goal**2/(2*V*h),15))


if __name__=="__main__":
    main()
