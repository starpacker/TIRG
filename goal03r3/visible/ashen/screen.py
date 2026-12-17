"""Sensitivity planning only; see certificate.py for rigorous version."""
from math import *
M={16:(.00692,.000166,.00288,.000008),24:(.0115,.000448,.0001,.000029),28:(.01414,.000673,.000156,.00005),32:(.01704,.000974,.000236,.000081),40:(.02367,.001866,.000504,.0002),48:(.03138,.003263,.00101,.000463)}
def test(n,e,o,D=.9,c=.33,r=.041):
 b=D/64
 e=sqrt(64*e*1e-9)+sqrt(n)*.000005126
 o=sqrt(64*o*1e-9)+sqrt(n)*.000006847
 L=(exp(2*b*n)-1)/(exp(2*b)-1)
 E=min(sum(max(cosh(2*b*j)/t,sinh(2*b*j)) for j in range(n))*(t*e*e+o*o)for t in [i/10 for i in range(10,51)])
 q=sqrt(E)+.000032*n
 W=(sqrt(L*(e*e+o*o))+.000032*n)**2
 z,m4,m6,m8=M[n]
 m2=z+.2*sqrt(m4)
 m4=m4+.2*sqrt(m8)
 m6*=4
 m8*=8
 A=sqrt(m4*.25+m6/24+m8/576)
 startup=.52*A*A+1.03*A*q+.72*q*q
 X=1.11*m2+11*W
 Y=1.43*m4+23*W
 x0=X;y0=Y
 k=2*c/(1+2*c)
 d=1-k*r
 heat=0;C=0;b0=0
 for j in range(64-n):
  m=.000435-7.5e-7*j
  s=.000145
  w=m*m+s*s
  q=m*X+s*sqrt(Y-X*X) if m*m*Y>=w*X**2 else sqrt(w*Y)
  fee=q+d*d*w
  heat+=d*d*fee+k*r*r*m
  Y+=12*d*d*fee
  X+=2*d*d*m
  C+=2*sqrt(sqrt(w)*4.26/16000)*(.00228*j)**2
  b0+=.53*(sqrt(2*sqrt(w))+.00115)**4+2*3.37/16000*(.00228*j)**4
 J=.03*Y
 H=(64-n)*1.04*1.061*(.0009*J+2*.000145*sqrt(.08*J))
 slope=(sqrt(H)+(.28-r)*sqrt(b0))**2/(4*1.16-1/c)
 trigger=(64-n)*(.72*.000015206+322e-9)
 upper=(startup+heat+trigger+slope+C*sqrt(X))/(1-exp(-3.34))
 print(n,*[round(t*1e6,2) for t in (W,startup,heat,trigger,slope,C*sqrt(X),upper)])
if __name__=='__main__':
 for e,o in [(0,0),(10,50),(20,100)]:
  print(e,o)
  for n in M:test(n,e,o)
