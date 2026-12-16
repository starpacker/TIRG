"""Uniform Fourier truncation and auxiliary algebra used in ../pupil/protect.py."""
from mpmath import iv
iv.dps=40
R=iv.mpf
c=2*iv.pi/5
err=sum(R('.8')/c**2*(abs(iv.cos(c*j)-iv.exp(R('-1.5'))*(-1)**j)/(10*(j-5))
        +1/(c*20*(j-5)**2)) for j in range(73,83))
print('Fourier error',err)
assert err<R('.00454')
assert iv.exp(R('-1.5'))-err>0 and 1+err<R('1.005')
# max_{s>=1}(1-s^-1/2)/s^2, attained at s^1/2=5/4.
assert R(4)**4/5**5 < R('.082')
