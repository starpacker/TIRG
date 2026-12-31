"""Verify a positive, volume-independent mean-square surplus in M1.
Algebra and polynomial enclosures only. No integration of the field."""
from fractions import Fraction as F
import check_bias as base

# interval in thousandths; weight reference, Q reference, integer quartic and lower price
ROWS = [
 (0,123,'.060',12,(6215,14158,-11502,2358),'2.045'),
 (123,191,'.15625',14,(50597,-4127,-23995,6444),'1.21'),
 (191,217,'.200',14,(61105,-15823,-21587,6245),'-.065'),
 (217,234,'.215',14,(55685,-16014,-18015,5244),'-.27'),
]
SURPLUS=F('.8')
def price(ref,qref,t,p,cap):
    check=base.check
    B,H,g0=base.bounds(ref,qref,t)
    a,b,c,d=(F(x,10000) for x in p)
    check(c<0,'cubic sign')
    v=[B[0],B[1]+b,B[2]+d,B[3]+18*base.ALO*c]
    e=[x/(1-H[3]) for x in H[:3]]
    gamma=(v[2]+v[3]*e[2])/(1-base.C+162*e[2])
    check(gamma>0 and v[3]-162*gamma*H[3]<0,'dual coefficients')
    vm=a+18*t*c+gamma*18*base.AHI*g0
    check(cap<=F(9,4),'Cauchy mean cap')
    c0=v[0]+gamma*24*base.P1+(v[3]-162*gamma)*e[0]+F(3,2)*max(0,vm)
    c1=v[1]+gamma*18*t+(v[3]-162*gamma)*e[1]
    z=min(cap,max(F(0),c1/(2*gamma*base.C)))
    return c0+c1*z-gamma*base.C*z*z

from check_bias import ceildiv, check

def riccati(p, energy, L=4096):
    # Integer F_i = D*f(i/L).  2 f' + P - f^2 >= energy everywhere.
    # Quadratic interpolation error of P below its chord <= H/(8 L^2).
    D = 10**14
    a,b,c,d=p
    ext=d*512-abs(c)*64-abs(b)*8-abs(a)
    check(ext>0 and 8*ext>10000*energy,'exterior')
    H=2*abs(b)+48*abs(c)+768*d
    den=10000*L**4
    def required(i):
        P=i*(a*L**3+i*(b*L**2+i*(c*L+i*d)))
        return ceildiv((int(energy*10000)*L**4-P+H*L**2//8)*D**2,den)
    check(H*L**2%8==0 and (energy*10000).denominator==1,'integer input')
    f=0
    prev=required(-8*L)
    for i in range(1-8*L,8*L+1):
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

def main():
    # Common caps on short closed subintervals. Every interior price lies
    # below an endpoint price before taking the maximum over (m,z).
    start=0
    for lo,hi,r,q,p,E in ROWS:
        base.check(start==lo and hi>lo,'mass coverage')
        start=hi
        rate=F(E)
        riccati(p,rate)
        vals=[]
        for l in range(lo,hi,4):
            a=F(l,1000)
            b=F(min(l+4,hi),1000)
            cap=6*b+SURPLUS
            vals.extend(price(F(r),F(q),t,p,cap) for t in (a,b))
        upper=max(vals)
        print('beta',lo,hi,'/1000 lower',E,'upper x1e-6',base.ceildiv(10**6*upper.numerator,upper.denominator),flush=True)
        base.check(upper<rate,'strict energy certificate')
    base.check(start==234,'covered all negative masses')
    print('PASS: for all sufficiently large R,T, mean square > 6 beta + 0.8.')

if __name__=='__main__':
    main()
