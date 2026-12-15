from odd import *
# a and b are taken from 03R.3 audit, run separately in replay.
a,b,extra=map(R,('.121198','.126590','1.5e-9'))
cap=R(1)
delta=iv.exp(-(iv.sqrt(-iv.log(prob(cap)))-iv.sqrt(cap))**2)
def pay(h,d):return 2*iv.sqrt((h+delta*iv.log(2/delta))*d)
# bound excess above cap on H for true p using 3+ residual
h=3*delta+extra+iv.sqrt(2*a*delta)
back=3*delta+extra
hot=pay(h,back)
# stopped law
u=R(22)
cold=u*delta+iv.exp(1)*(iv.sqrt(24*iv.exp(-u*u/12))+iv.sqrt(2*tab[4675]))
d=layers()
err=(d+iv.sqrt(2*tab[1550]))*iv.sqrt(128*m)+hot+cold
print('hit/hot/cold',delta,hot,cold)
print('odd error and final KL',err,a+b+32*m+err)
# Conditional projection onto forward 64. Its extra variance is absorbed by ST.
v0=32*m
D=d+iv.sqrt(2*tab[1550])
assert D<2*iv.sqrt(v0)
upper=a+b+v0+D*iv.sqrt(v0)+hot+cold
print('endpoint projected',upper)
assert upper<R('.344')
# For the stopped path E S_window is exactly twice the tilted part
# of its window clock, at most twice the true active window clock.
window=16*(m+iv.sqrt(s)*R('.42132'))+3*R('1.43e-10')+extra
upper=a+b+2*window+D**2/2+hot+cold
print('window compensation',window,upper)
assert upper<R('.325')
