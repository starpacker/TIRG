"""Deterministic one-point Fisher/virial certificate. Standard library only."""
from fractions import Fraction as F
from math import isqrt

# beta_max, excluded mean upper endpoint, trial reference Q, potential,
# Riccati lower constant, interval of masses to check.
TRIALS = [
    (".234", ".04",  "17.2", (25024,-16624,-5397,2226), "-1.222", ".215"),
    (".215", ".19",  "16.2", (25998,-17999,-6029,2567), "-1.199", ".200"),
    (".200", ".29",  "15.5", (27461,-19325,-6716,2901), "-1.209", ".175"),
    (".175", ".41",  "14.9", (29028,-20763,-7754,3410), "-1.122", ".15625"),
    (".15625", ".47","14.0", (27638,-20087,-7909,3531), "-.887", ".14"),
    (".15625", ".06","14.0", (27638,-20087,-7909,3531), "-.887", "0"),
]
P0, P1 = F("3.14159265"), F("3.14159266")
A2 = F(".0972")
ALO, AHI = F(".311769145"), F(".311769146")
C = A2/8

def check(cond, message):
    if not cond:
        raise ArithmeticError(message)

def atan(v, m):
    return sum(F((-1)**j, (2*j+1)*v**(2*j+1)) for j in range(m+1))

def ceildiv(x, y):
    return -(-x // y)

def riccati(p, energy, L=4096):
    # Integer F_i = D*f(i/L).  2 f' + P - f^2 >= energy everywhere.
    # Quadratic interpolation error of P below its chord <= H/(8 L^2).
    D = 10**14
    a,b,c,d=p
    check(d*125-abs(c)*25-abs(b)*5-abs(a)>0 and energy<0, 'exterior')
    H=2*abs(b)+30*abs(c)+300*d
    den=10000*L**4
    def required(i):
        P=i*(a*L**3+i*(b*L**2+i*(c*L+i*d)))
        return ceildiv((int(energy*10000)*L**4-P+H*L**2//8)*D**2,den)
    check(H*L**2%8==0 and (energy*10000).denominator==1,'integer input')
    f=0
    prev=required(-5*L)
    for i in range(1-5*L,5*L+1):
        nxt=required(i)
        # Trial next value, then check both endpoint inequalities exactly.
        g=f+ceildiv(f*f+prev,2*D*L)
        for _ in range(10):
            deficit=g*g+nxt-2*D*L*(g-f)
            if deficit<=0:
                break
            g+=ceildiv(deficit,2*D*(L-64))
        check(2*D*L*(g-f)>=max(f*f+prev,g*g+nxt), 'Riccati integer certificate')
        f,prev=g,nxt
        check(abs(f)<=64*D,'Riccati size')
    check(f<=0,'right jump sign')

def weights(t_ref, Q_ref, i, cells):
    z_ref=F('2.85')
    r=F(2*i+1,2*cells)
    y=9*r*r-t_ref
    s=y+z_ref/6
    v=y*y+y*z_ref/3+Q_ref/36+4*A2*r*r*F('.44')/3
    # The approximations choose a fixed witness, not numerical bounds.
    scale=10**6
    theta=F(isqrt(int(v*scale**2)),scale)
    d=F(int(2*scale/(s+theta)),scale)
    check(theta>t_ref and d>0,'positive slopes')
    return theta,d

def bounds(t_ref,Q_ref,t,cells=128):
    # All sums first omit 4 pi. Integrate the polynomial exactly on each cell.
    S=10**16
    def ceil(x):
        return ceildiv(x.numerator*S,x.denominator)
    j0=g0=g1=0
    h=[0]*4
    hk=[0]*4
    for i in range(cells):
        theta,d=weights(t_ref,Q_ref,i,cells)
        w=[F((i+1)**n-i**n,n*cells**n) for n in (3,5,7,9)]
        j0+=int(d*w[0]*S)
        g0+=int(d*w[1]*S)
        g1+=ceil(d*w[1])
        for offset,target in ((0,h),(1,hk)):
            a,b,c=w[offset:offset+3]
            u=theta-t
            iv=[(u*u*a+18*u*b+81*c)/(4*theta),(u*a+9*b)/(12*theta),
                a/(144*theta),A2*b/(3*theta)]
            for l,x in enumerate(iv):
                check(x>=0,'coefficient positivity')
                target[l]+=ceil(d*d*x)
    Jlo=4*P0*j0/S
    glo=4*P0*g0/S
    ghi=4*P1*g1/S
    B=[4*P1*x/S/Jlo**2 for x in h]
    Fg=[-4*P1*x/S for x in hk]
    Fg[0]+=2*glo
    return B,Fg,ghi

def upper(t_ref,Q_ref,t,m0,p):
    B,H,g0=bounds(t_ref,Q_ref,t)
    a,b,c,d=(F(x,10000) for x in p)
    check(c<0 and a+18*t*c>=0 and m0>0,'sign of mean terms')
    v=[B[0]+(a+18*t*c)*m0,B[1]+b,B[2]+d,B[3]+18*ALO*c]
    e=[x/(1-H[3]) for x in H[:3]]
    gamma=(v[2]+v[3]*e[2])/(1-C+162*e[2])
    check(gamma>0 and v[3]-162*gamma*H[3]<0,'dual multiplier signs')
    c0=v[0]+gamma*(24*P1+18*AHI*m0*g0)+(v[3]-162*gamma)*e[0]
    c1=v[1]+gamma*18*t+(v[3]-162*gamma)*e[1]
    def price(z):
        return c0+c1*z-gamma*C*z*z
    cut=F('1.7')
    x=max(cut,c1/(2*gamma*C))
    y=min(cut,max(0,(c1+F('.25'))/(2*gamma*C)))
    return max(price(x),price(y)+F('.25')*y-F('.425'))

def main():
    check(P0<16*atan(5,11)-4*atan(239,4) and
          16*atan(5,10)-4*atan(239,5)<P1,'pi')
    check(ALO**2<A2<AHI**2,'drive')
    for high,m,q,p,E,low in TRIALS:
        hi,lo,Q0,m0,energy=map(F,(high,low,q,m,E))
        riccati(p,energy)
        a,b,c,d=p
        riccati((a,b+2500,c,d),energy+F('.425'))
        ub=[upper(hi,Q0,t,m0,p) for t in (lo,hi)]
        print(f'beta in [{low}, {high}] m > {m}    lower {E}, upper at endpoints',
              *(ceildiv(z.numerator*10**6,z.denominator) for z in ub), 'x 1e-6')
        check(max(ub)<energy,'strict contradiction')

if __name__=='__main__':
    main()
