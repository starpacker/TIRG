"""Independent numerical replay of the frozen auxiliary budget.

This diagnostic uses floating quadrature, not interval arithmetic. It does
not import the generator, price, Gaussian-shift or main certification code.
"""
from pathlib import Path
import math
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm, binom

here = Path(__file__).resolve().parent
shells = sorted({9*(a*a+b*b+c*c) for a in range(4) for b in range(4)
                 for c in range(4) if a*a+b*b+c*c <= 9})


def fourth_check():
    # E h_i^2 h_j^2 = sum over matching even orders in both Wick squares.
    def pair(i,j):
        return sum(math.comb(i,m)*math.comb(j,m)*math.comb(2*m,m)
                   for m in range(min(i,j)+1))
    low = sum(pair(i,j) for i in range(5) for j in range(5))
    assert (low,pair(5,5),pair(6,6)) == (1395,4653,35169)
    # Triangle in L4 from low orders, order 5, order 6.
    ratio = (low**.25 + (.006324*pair(5,5)**.25 +
                         .000538*pair(6,6)**.25)/math.sqrt(.025))**4
    assert ratio < 1800
    print("Relative fourth bound and adopted absolute fourth",ratio,1.125)


def dy(k):
    return .04 if k == 0 else 2.029*k/50


def ydebit(k,x):
    # Expand the two increments in powers of distance.
    z = .83*x + .034*x*x
    t = .4*x + .0201*x*x
    linear = dy(k) + (.095*(k+2.974) if k in (9,18,45) else 0.)
    return x*linear + (.81+.02*k+5.2/6)*z + z*z/6 + 3.9*t + 3*t*t


def shifted_excess(d):
    b = 9.5 + max(ydebit(k,d)-ydebit(k,1.6) for k in shells)
    return max(0.,b*b*1.6/.96-151.)


def sixth(d):
    lost = max(map(dy,shells))*max(0.,d-3.2)
    return 4*lost**3/(27*(.05/6)**2)


def tails(q):
    # Radius distribution dominated by the positive part of N(-q,1).
    # Both costs vanish at zero. Direct integration over the support.
    def integral(f,start):
        v,err = quad(lambda d:f(d)*norm.pdf(q+d),start,np.inf,
                     epsabs=2e-14,epsrel=2e-11,limit=300)
        assert err < 1.e-11
        return v
    # sup_{x>t} (x-t)/x^a = (a-1)^(a-1)/(a^a t^(a-1)).
    def ratio(t,a):
        return (a-1)**(a-1)/(a**a*t**(a-1))
    p = 1.125*ratio(135,2)/.96**2
    c = (1+1/.6)/(.96*(4*.16)**2)
    r = .000832*ratio(72,1.5)*c**1.5
    b = integral(shifted_excess,1.6)
    h = integral(sixth,3.2)
    print("quantile, p, R, Y, D, tail sum",q,p,r,b,h,p+r+b+h)
    return p+r+b+h


def center_test(raw):
    z = np.concatenate([np.load(raw/("part%02d.npz"%i))["center"]
                        for i in range(2)])
    assert z.shape == (20000,6) and np.isfinite(z).all()
    signed = np.column_stack(([2.6,.83,.65,.4]-z[:,:4],z[:,4:]))
    failures = int(np.count_nonzero(signed.min(axis=1) <= .0001))
    # Only the single registered inversion on number of failures.
    print("Center failures, marginal minima",failures,signed.min(axis=0))
    logprob = binom.logcdf(failures,20000,norm.sf(2.8))
    print("log probability under q=2.8",logprob)
    assert logprob <= -7


def replay():
    fourth_check()
    extra = tails(2.8)
    tails(2.6)
    raw = here/"raw"
    paths = [raw/("part%02d.npz"%i) for i in range(32)]
    if all(p.exists() for p in paths[:2]):
        center_test(raw)
    if not all(p.exists() for p in paths):
        print("Incomplete. No partial test of the 320000 node sample.")
        return
    y = np.stack([np.load(p)["y"] for p in paths])
    assert y.shape == (32,10000,3)
    assert np.isfinite(y).all() and np.all(y>=0)
    J,p2,rad = y.reshape(-1,3).T
    n = len(J)
    assert np.max(J)<=358 and n==320000
    # Sanity checks only, no new selection. Radius squared is chi2(123).
    print("Radius mean, variance, standardized mean error, unique count",
          rad.mean(),rad.var(),(rad.mean()-123)/math.sqrt(246/n),len(np.unique(rad)))
    print("Observed p fourth/second^2",np.mean(p2*p2)/np.mean(p2)**2)
    t = .025*(1-math.sqrt(14*1800/n))
    print("p squared mean, rejection edge",np.mean(p2),t)
    assert np.mean(p2)+1e-6 < t
    # E[(359-X)/(359-u)]<=1 when EX>=u. Solve the log test at 7.
    logs = math.fsum(math.log1p(-x/359) for x in J)
    cap = -359*math.expm1((logs-7)/n)
    logtest = logs-n*math.log1p(-cap/359)
    print("J mean, full charges, cap upper, log product",J.mean(),
          (J==358).sum(),cap,logtest)
    assert abs(logtest-7)<1.e-8
    # Compare the log product to a looser bound via -log(1-x)<=x/(1-x).
    relaxed = np.mean(J/(359-J))*359 + 7*359/n
    ordinary = J.mean()*359/(359-J.max()) + 7*359/n
    print("Looser cap figures, individual and worst denominator",relaxed,ordinary)
    assert cap <= relaxed+1e-12 and relaxed <= ordinary+1e-12
    total = cap+extra
    print("Analog numerical budget, remaining to .0224832761477611",
          total,.0224832761477611-total)
    print("Diagnostic T upper and curvature lower",.00165*(total-.0224832761477611),
          5.76*.00165*(.0224832761477611-total))
    print("Conditional diagnostic only. No statement on the camera KL.")


if __name__ == "__main__":
    replay()
