"""B ring at h=3/4. See B_LAG_ZH.md and run b_static.py first.
All certificates use rational arithmetic. No simulation or external packages.
"""
from fractions import Fraction as F
from math import comb, factorial
from finite_lag import check, em
from clip2 import upper, lower, exp_negative_upper

m, D, b, u, v, h = map(F, (".8", ".85", ".7", ".4", ".085", ".75"))
U, C1, C2 = map(F, (".45868", ".091", ".018"))
noise, cap = F(".16"), F(8)


class Poly(tuple):
    """Increasing power order. Every coefficient is a Fraction."""
    def __new__(cls, x):
        if isinstance(x, (int, F, str)):
            x = [x]
        return tuple.__new__(cls, map(F, x))

    def __add__(self, y):
        y = Poly(y)
        a = [F(0)] * max(len(self), len(y))
        for p in (self, y):
            for i, v0 in enumerate(p):
                a[i] += v0
        return Poly(a)

    __radd__ = __add__

    def __neg__(self):
        return Poly(-v0 for v0 in self)

    def __sub__(self, y):
        return self + (-Poly(y))

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = Poly(y)
        a = [F(0)] * (len(self)+len(y)-1)
        for i, t in enumerate(self):
            for j, q in enumerate(y):
                a[i+j] += t*q
        return Poly(a)

    __rmul__ = __mul__


X = Poly([0, 1])
J = F("1.7") - F(".9")*X + 4*u*U
d = F("2.45") - F(".9")*X
W = 2*(1-X*X)


def bernstein(p):
    # Convert p(2y-1) to Bernstein coefficients on [0,1].
    n = len(p)-1
    a = [2**j * sum(p[k]*comb(k,j)*(-1)**(k-j) for k in range(j,n+1))
         for j in range(n+1)]
    return [sum(a[k]*F(comb(i,k),comb(n,k)) for k in range(i+1)) for i in range(n+1)]


def positive(c, depth=0):
    if min(c)>0:
        return depth
    check(depth<15, "Bernstein certificate unresolved")
    left, right = [c[0]], [c[-1]]
    while len(c)>1:
        c = [(x+y)/2 for x,y in zip(c,c[1:])]
        left.append(c[0])
        right.append(c[-1])
    return max(positive(left,depth+1), positive(right[::-1],depth+1))


def terms(t):
    # R=Re(lambda*t*E), S=Re((1-lambda*t*d)*E),
    # H bounds the integrated memory coefficient from above.
    re, im = -D*t, b*t
    x, y = Poly(1), Poly(0)
    for n in range(40, 0, -1):
        x, y = 1+d*(x*re-y*im)*F(1,n), d*(x*im+y*re)*F(1,n)
    R = x*re-y*im
    S = x-d*R
    a = D*t*(d-m)
    integral = Poly(0)
    for n in range(24, -1, -1):
        integral = F(1,factorial(n)*(n+2))-a*integral
    H = integral*((D**2+b**2)*em(m*D*t,24)*t**2)
    return R, S, H


def circle_mean(p):
    check(len(p)<=9, "requires degree strictly below N")
    return sum(p[i]*F(comb(i,i//2),2**i) for i in range(0,len(p),2))

def certify(name, p, R, S, H, majorant, weight, V, amplitude, goal, cost):
    # Both the combined R and combined S errors are < 10^-10.
    tol = F(1,10**10)
    speed = S+H*d*d
    depth_b = positive(bernstein(majorant-speed-tol))
    numerator = R*J+S+H*(J-d)*(J-d)-majorant+tol*(J+1)
    depth_p = positive(bernstein(J*p-weight*numerator))
    raw = circle_mean(p)+cost
    g = 1/m+noise
    clip_loss = 2*g*(1+g)*exp_negative_upper(cap**2/(4*g))/cap
    if name=="single_site":
        clip_loss *= 1+2*v   # clipping the positive same-time term can only help
    check(raw+clip_loss < -goal, name+" marginal")
    print(name, "depth_B",depth_b,"depth_majorant",depth_p)
    print("  mean_p_le",upper(circle_mean(p)), "raw_le", upper(raw),
          "clip_cost_le", upper(clip_loss),"cut_le",upper(raw+clip_loss))
    print("  delta",str(goal),"V_le",upper(V),
          "one_test_rate_ge",lower(2*goal/(h*amplitude**2),12),
          "unrestricted_density_ge",lower(goal**2/(2*V*h),15))


def main():
    check(b**2 <= 3*D**2, "Euclidean contraction")
    check((D**2+b**2)*(2*h)**2*F("3.35")**2 <= 6**2, "phase bound")
    check(2*7*F(6**41, factorial(41)) < F(1,10**10), "exp remainder")
    check(2*v<1 and m<F("1.55"), "signs")
    R1,S1,H1 = terms(h)
    R2,S2,H2 = terms(2*h)
    p = Poly("-.3676298914 -.1284344849 -.0437560682 -.0079717014 .0007152086 "
             ".0009649607 .0003563308 .0001195095 .0000343208".split())
    q = Poly("-.7250758491 -.2841030703 .6356375371 .2687616337 .0911215800 "
             ".0176621318 -.0008345492 -.0023197445 -.0008435073".split())
    c0, c1 = F(".847"), F("-.06")
    V = cap**2*(1+v)**2*((2+2*v)**2/m + noise*(2+4*v*v))
    certify("single_site",p,R2-2*v*R1,S2-2*v*S1,H2+2*v*H1,c0+c1*X,Poly(1),
            V,cap*(1+v),F(".0015"),c0*U+c1*C1+v*v*(U+noise))
    c = F(".845")
    certify("two_site",q,R2,S2,H2,Poly(c),W,2*cap**2*(4/m+2*noise),cap,
            F(".0011"),c*(U-C2))


if __name__=="__main__":
    main()
