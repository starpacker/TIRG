"""All five bare source signs at the physical drive, with revised power bounds."""
from proof import *
def run():
 m=-certify([F()]*9,F('3.5'),F('.6'),linear=F(-1))
 M=certify([F()]*9,F('3.5'),F('.6'),linear=F(1))
 assert m>F('.654') and M<F('.996')
 caps=['.09259','.051257','.02839','.02194','.01433']
 U={};V={}
 for k,l,v in zip([9,18,36,45,72],['.2077','.082','.0633','.0251','.0229'],caps):
  U[k]=certify(unit(k),F(l),F('2.8'))
  V[k]=1+k+F('4.313')/2+F('1.631')/(4*size[k])
  assert U[k]<F(v)
 for j,L in enumerate([(9,45,72),(18,18,72),(9,36,45),(9,18,45),(9,9,18)]):
  d=[F(sum(L)-2*j,50) for j in L]
  low=sum(x*(1/U[j] if x>0 else V[j]) for j,x in zip(L,d))
  hi=sum((x-m)*(1/U[j] if x<m else V[j]) for j,x in zip(L,d))
  P=1/prod(V[j] for j in L)
  print('triad, normalized lower/upper, paired negative magnitude >',L,float(low),float(hi),float(-P*hi))
  assert low>F(['29.09','2.05','28.23','8.36','7.77'][j])
  assert hi<F(['-49.25','-62.65','-30.61','-39.66','-19.13'][j])
  if j==3:assert -P*hi>F('.003178')
 print('B curvature lower',float(F('.72')/V[45]+F('2.88')/V[18]))
 rho=F('2.670105867352688')
 rate=30*(1+rho*M*M)+5*(rho*F('1.356')-1)**2/2
 assert rate<F('11.25')**2 and F('.72')/V[45]+F('2.88')/V[18]>F('.15085')
 print('conditional 78 norm',float(up(rate)))
if __name__=='__main__':run()
