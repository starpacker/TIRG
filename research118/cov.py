from pathlib import Path
from mpmath import iv
root=Path(__file__).resolve().parents[1]
exec((root/'research116/clock.py').read_text())
iv.dps=44
Q=iv.mpf
def conv(v):return Q(v.numerator)/v.denominator
X,Y,B,C=map(conv,[X,Y,B,C])
sqrt=iv.sqrt
assert M<F('.000466') and s<F('.000176')
m=Q('.000466');sd=Q('.000176')
bound=(sqrt(2*sqrt(m*m+sd*sd))+Q('.00115'))**2
assert sqrt(Q('.0005'))*Q('.146')**2*Q(525)**Q('.25')/2<Q('.00115')
cap=Q('.116')
assert Q('.0005')*Q('15.168')**2<cap
h=(iv.exp(cap)-1)/cap
b=sqrt(64*(h-1)*bound**2/cap+2*B)
chi=sqrt(64*h*bound)
total=.0
for gg,ll,rr in [('.78','.085','.094'),('.76','.093','.105'),('.8','.078','.083')]:
 gamma=Q(gg);lam=Q(ll);r=Q(rr)
 l=iv.log(1+1/lam)
 for zz,rrr in [(Q('.684'),Q(31)/32),(Q('.587'),Q(4)/5)]:
  assert zz*l*(1+(2*(1+lam)*l)**(-rrr))<gamma*8/3
 t=sqrt(1-r)
 assert t-r*iv.log((1+t)/(1-t))/2<gamma
  # chi^2 <= h * (1.04*2T + 26 e^2)
 threshold=iv.log((1+gamma)/(1-gamma))/2
 extra=64*h*(Q('2.08')*r*r*(m*Y/threshold**2+sd*sqrt(Y))+26*Q('.00115')**2*r*r*Y/threshold**2)
 excess=sqrt(extra)+sqrt(64*h*cap)*C
 u=Y/X
 z=sqrt(u)
 j=X/2-X/u*iv.log((iv.exp(z)+iv.exp(-z))/2)+X*(1-(iv.exp(2*z)-1)/(iv.exp(2*z)+1)/z)**2/6+B+sqrt(X)*C
 a=3*gamma-1
 w=Q('.266')*sqrt(Y)
 loss=(1+lam)*(j-w*w/6+(w+C+excess+(1-gamma)*b)**2/(4*a)+64*(gamma*Q('.000061049')+Q('28e-9')))
 print(gg,b,chi,excess,loss)
