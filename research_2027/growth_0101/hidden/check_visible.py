"""Exact linear regression controls for VISIBLE_ZH.md and RETURN_ZH.md.

The auxiliary Ornstein-Uhlenbeck process dX=(-I+wJ)Xdt+sqrt(2/V)dW has
stationary covariance I/V. Only its second coordinate is observed.
These checks concern identities, without treating the M1 law as Gaussian.
"""
from fractions import Fraction as Q

for V in [1, 7, 1024, 10**9]:
    var=Q(1,V)
    for w in [Q(-7,4),Q(0),Q(5,9),Q(11)]:
        # K_t = exp(-t) cos(w t), hence K'(0)=-1,
        # K''(0)=1-w**2 and M(s,t)=-exp(-s-t)sin(ws)sin(wt)/V.
        K1, K2 = -1,1-w*w
        assert -V*var*(K2-K1*K1)==w*w
        for a in [Q(1,7),Q(2),Q(1000)]:
            den=(a+1)**2+w*w
            projected=(a+1)/den
            hidden=w/den
            U=a*projected
            # Forward residual variance = hidden initial component plus
            # the forward heat contribution evaluated by OU isometry.
            initial=V*var*(a*hidden)**2
            heat=V*var*a/den
            assert U-U*U == initial+heat
            assert U-U*U == (1-(2*U-1)**2)/4
            # Exact negative conditional past derivative and projected
            # compressed resolvent formula agree, with the claimed sign.
            direct=V*var*a*a*w*hidden
            projected_formula=V*var*a*a*(K1*projected-(a*projected-1))
            assert direct==projected_formula==a*a*w*w/den
            assert direct>=0
print("OK: projected variance, heat remainder, signed derivative, Laplace formula")
