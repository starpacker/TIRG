"""Rigorous upper enclosures for the fixed-lag endpoint correlation.
Only fractions enter the decisions. No trajectories, transfer tables or installed packages.
"""
from fractions import Fraction as F
from math import factorial

def check(ok, label):
    if not ok:
        raise ArithmeticError(label)

def down(x,digits=7):
    return F(x*10**digits // 1,10**digits)
def up(x,digits=7):
    return -down(-x,digits)
def show(x):
    return f"{float(x):.7f}"

def em(x,n):
    # Taylor through even n is an upper bound, odd n a lower bound.
    check(x>=0,"x")
    return sum((-x)**k/factorial(k) for k in range(n+1))

def cos_up(x):
    # Taylor at zero through order 25; derivative in the remainder has modulus <=1.
    return sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(13))+abs(x)**26/factorial(26)

def integral_up(x):
    # Integral from 0 to 1 of s exp(-xs).
    check(x>=0,"kernel")
    return sum((-x)**k/(factorial(k)*(k+2)) for k in range(21))

def onsite(a,u):
    lo,hi=F(0),F(41)/a
    for n in range(39,-1,-1):
        lo,hi=F(n+1)/(a+2*u*hi),F(n+1)/(a+2*u*lo)
    return lo,hi

def envelope(m,c,u):
    # c=q*k. q>=2, hence q*k^2 <= c^2/2.
    a=m+c
    lo,hi=onsite(a,u)
    alpha=1/hi
    check(alpha>c,"Neumann expansion")
    V=1/alpha+c*c/(2*alpha**2*(alpha-c))
    upper=up(V,4)
    low=F(0)
    for _ in range(2000):
        if (low+F(1,1000))*(a+4*u*(low+F(1,1000)))>=1:
            break
        low+=F(1,1000)
    check(0<low<upper and low*(a+4*u*low)<1,"variance bracket")
    return low,upper,down(alpha)

def part(l,r,t,m,c,u,D,b):
    # U in [l,r]. Use Lipschitz continuity of cosine on the phase interval.
    x0,x1=b*t/r,b*t/l
    z=min(F(1),cos_up((x0+x1)/2)+(x1-x0)/2)
    small=em(D*t/l,25)
    check(small>0,"exp bound")
    direct=z*(r*em(D*t/r,26) if z>=0 else l*small)
    defect=max(F(0),m+c+4*u*r-1/r)
    memory=(D*D+b*b)*defect*em(m*D*t,20)*t*t*integral_up(D*t*(1/r-m))
    return direct+memory

def certify(name,m,c,u,D,b,goal):
    t=F(3,2)
    l,r,alpha=envelope(m,c,u)
    n=128
    bound=max(part(l+(r-l)*j/n,l+(r-l)*(j+1)/n,t,m,c,u,D,b) for j in range(n))
    # For Y, subgaussian proxy g. Bound sqrt(g) by (g+1)/2.
    g=1/m+F(4,25)
    cap=F(5)
    clipping=2*g*(1+g)*em(cap**2/(4*g),46)/cap
    check(clipping>0,"clip")
    total=up(bound+clipping)
    check(total < -goal, name+" margin")
    h=t/2
    print(name,"alpha_ge",show(alpha),"U_interval",show(l),show(r))
    print("  uncut_le",show(up(bound)),"clip_cost_le",show(up(clipping)),
          "cut_le",show(total),"certified_delta",str(goal))
    print("  one_site_rate_ge",show(down(2*goal/(h*cap**2))))
    c0=F(".003")
    check(D*D+b*b <= (2*D+c0/(2*u))**2, "quartic")
    check(c0<=D*u/2, "difference")
    check((m+c)**2*D*D >= (D*D+b*b)*c*c, "linear")
    check(m>=1 and 4*t*c0<m,"source")
    moment=1/(1-4*t*c0/m)
    # Replace (1+sqrt(moment))^2 by 2(1+moment).
    C2=2*cap*cap*(2*(1+moment)+2*D*t*moment+F(8,25))
    check(C2<=330,"transport")
    print("  C_squared_le",show(up(C2)),"unrestricted_density_ge",str(down(goal**2/(330*h),12)))
    if b*b<=3*D*D:
        K=F(4,25)+(1-em(2*m*D*h,21))/m
        print("  true_conditional_K_le",show(up(K)),
              "same_K_rate_density_ge",show(down(2*goal/(h*up(K)))))

if __name__=="__main__":
    certify("A",F("1.1"),F(".6"),F(".25"),F(".7"),F(".9"),F(".007"))
    certify("C",F("1.4"),F(".4"),F(".15"),F(".6"),F("1.05"),F(".05"))
