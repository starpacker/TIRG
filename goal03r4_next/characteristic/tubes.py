"""Rigorously price a second-moment obstruction of the uncut Gaussian change of law.
Independent inequalities on static balls; no path arrays or transitions are generated.
"""
from mpmath import iv
iv.dps=60
R=iv.mpf
h=R('.001')
c=iv.sqrt(R(11994))
r=R('1e-22')
delta=R('1e-6')
def check():
    # All field balls are inside radius 2 delta from the appropriate constant.
    assert c+2*iv.sqrt(123)*delta<110
    assert 82+110**2/2<6200
    assert 2000*c+6200*2*delta<220000
    # Uniform-energy bound and gate probability on all balls.
    V=c*c/2+c**4/24
    assert V+220000*2*delta<6000001
    innovation=(2+6200*h)*2*delta
    assert innovation<R('.00002')
    D=2*220000*2*delta+innovation**2/(4*h)
    assert D<1 and -123*iv.log(4*iv.pi*h)/2-innovation**2/(4*h)>0
    # Near the only perturbed center the centered score is zero.
    F=81*delta**2
    dF=81*iv.sqrt(123)*(2*delta+r)*r
    A=h*R('.02')**2*(F+R([-1,1])*dF)**2/4
    s=R('.01')*(dF*innovation+F*(2+6200*h)*r)
    small=81*iv.sqrt(123)*r*r
    smallA=h*R('.02')**2*small**2/4
    smalls=R('.01')*small*innovation
    assert A>R('6e-28') and A<R('7e-28') and s<R('1e-31')
    assert smallA<R('1e-87') and smalls<R('1e-47')
    # exp(-|s|) <= T210(s) <= exp(|s|). Enough to price an A-even or B raw sign.
    plus=iv.exp(-A+s+63*smalls)
    minus=iv.exp(-64*(smallA+smalls))
    assert minus-plus>R('5e-28')
    # 113-state event under the passive two-ended extension.
    logvolume=113*123*iv.log(2*r/iv.sqrt(123))
    passive=logvolume-6000001-123*iv.log(2*iv.pi)/2-112
    assert passive>-6800000
    # Under the reference only the 16 central transitions are Gaussian.
    # Projection to the constant mode alone bounds the event probability.
    norm=(2-3*h)*c-4*delta
    reference=-16*norm**2/(4*h)
    assert reference<-190000000
    single=2*passive+2*iv.log(R('2e-28'))-reference
    assert single>176000000
    # For active observations in the tubes the mean in noise units has norm < 1e-18.
    assert r*iv.sqrt(5/R('.000223'))<R('1e-18')
    # Numerator norm with polynomial P32 >= exp(-64), K >= exp(-1).
    paired=2*single-129
    assert paired>352000000
    print('A on perturbed center tube, |s| upper',A,s)
    print('log passive floor, log reference ceiling',passive,reference)
    print('log one-copy second-moment floor, log paired variance floor',single,paired)
    # Cut all 113 states at quartic energy 1280, under the passive law.
    # Cauchy-Schwarz against a 64-step T210 density (at either orientation).
    leak=iv.exp(480+(iv.log(113)+R('2.172')-1280)/2)
    assert leak<R('1.1e-68')
    print('per-orientation L1 loss upper after quartic cut',leak)
if __name__=='__main__':check()
