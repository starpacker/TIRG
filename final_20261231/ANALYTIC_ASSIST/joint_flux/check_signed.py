"""Rational dual certificates. Only analytic polynomial and shell constants."""
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'fixed_bias'))
import check_bias as base
import check_clockgap as cg
from check_energy import riccati

a2 = base.A2
a_lo, a_hi = base.ALO, base.AHI
v = F(1, 24) - a2/9
g = F(3,4)
check = base.check


def shell(beta):
    B, H, hi = base.bounds(beta, 14, beta)
    cells = 128
    first = second = F(0)
    for i in range(cells):
        _, d = base.weights(beta, 14, i, cells)
        # Outward rounding before summing, so denominators stay small.
        mu = F((i+1)**5-i**5, 5*cells**5)
        first += int(d*mu*10**16)
        second += int(d*d*mu*10**16)+1
    lo = 4*base.P0*first/10**16
    c = 4*base.P1*second/10**16
    check(F('.4')<lo<hi<F('.45') and c>0, 'shell constants')
    return B, H, lo, hi, c


def virial(t, H, hi):
    # Trial 9 a sqrt(d Delta) <= 162 w Delta + epsilon d,
    # plus z^2 >= 6 z - 9. Variables G,z,Q,m.
    w = F('.15')
    e = a2/(8*w)
    return ([162*(1-w)+162*w*H[3],-18*t+162*w*H[1]+6*e,1-e+162*w*H[2],
             -18*a_hi*hi],24*base.P1-162*w*H[0]+9*e)


def fisher(t, B, source, i):
    if source == 'cg':
        _, p, E = cg.ROWS[i]
        p = (p[0], p[1]+p[4], p[2], p[3])
        riccati(p,F(E))
    else:
        _, _, _, p, E, _ = base.TRIALS[i]
        base.riccati(p,F(E))
    p1,p2,p3,p4 = (F(x,10000) for x in p)
    check(p3<0, 'negative cubic')
    return ([-B[3]-18*a_lo*p3,-B[1]-p2,-B[2]-p4,-p1-18*t*p3],B[0]-F(E))


def covariance(t, B):
    # Expand (X^2 - p X - h U/J - e)^2.
    p,h,e=F('-.5'),F(3),F('3.5')
    return ([36*p*a_hi-h*h*B[3],2*e-p*p-h*h*B[1],-1-h*h*B[2],
             -2*e*p+36*p*t+4*h],e*e+2*p*h+h*h*B[0])


def ward(t, limit, z):
    return ([0, 2*z+2*(z-6*t)/(limit-1), -1, 0],
            z*z+(z*z-(6*t)**2)/(limit-1))


def certify(t, limit, price, index, centre, threshold):
    B,H,lo,hi,c=shell(t)
    tests=[virial(t,H,hi), fisher(t,B,'cg',index),
           fisher(t,B,'bias',4) if t>F('.2') else covariance(t,B),
           ward(t,limit,centre)]
    coeff=[1-H[3]+c*v/(3*g), -H[1], -H[2], F(0)]
    loss=-H[0]
    for weight, (row, rhs) in zip(price,tests,strict=True):
        w=F(weight,10**12)
        check(w>=0, 'positive multiplier')
        loss+=w*rhs
        coeff=[a-w*b for a,b in zip(coeff,row,strict=True)]
    # Crude caps z<=12, Q<=144, G<=z, 0<=m<=4.
    upper=loss+sum(max(F(0),a)*cap for a,cap in zip(coeff,(12,12,144,4)))
    # Report a rounded bound used in the text.
    cap=F(18979 if t>F('.2') else 22784,10**6)
    check(0 < upper < cap, 'dual certificate')
    check(lo>threshold and (lo-threshold)**2*v>t*limit*cap, 'signed gap')
    print('PASS: beta',str(t),'ratio',str(limit),'upper x1e9',
          int(upper*10**9)+1,'signed lower',str(threshold))


if __name__=='__main__':
    certify(F('.234'),F('1.30'),
            (6738596589,8495935145,2889685397,1679630857),
            6,F('3.1'),F('.002'))
    certify(F('.15625'),F('1.57'),
            (6815903009,6945021235,643654028,2110289616),
            8,F('2.9'),F('.0015'))
