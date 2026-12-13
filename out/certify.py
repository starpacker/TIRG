from finite import *
em=Q('2.71828');ep1=Q('2.71829')
assert ep(1)>em and ep(1)+Q(2,factorial(40))<ep1
# Poisson: x=4pi² in [39.4,40], lower bound pi via Machin.
assert 4*(16*(Q(1,5)-Q(1,375))-Q(4,239))**2>Q('39.4')
a=1/(em**39*ep(Q('.4')))
alias=160*a/(1-a*a)/(1-a)**2
assert alias<Q('1.3e-15')
for n in [64,128]:
 for H,d,k,N in [(400,90,32,120),(500,116,40,166),(650,150,44,204)]:
  _,high=check(n,H,d,k)
  # separately verify d no decrease
  t=Q('2.36') if H==650 else Q('2.10') if H==500 else Q('1.88')
  assert ep(t)>Q(2*H,123)
  assert clock(n,d)[0]<H-Q(123,2)*(1+t)
  eps=(2*n+1)*em**(-d)
  s=N//2
  cut=(5*s+3+2*ep1**s)*eps
  T=clock(n,k)[1]
  assert s>=T
  tail=em**(T-s)+em**(-s)+high
  print('alias relative, cut, tail',float(alias),float(cut),float(tail))
  if H==650:
   print("movement 650",core(H,Q(64,1000*n)))
   assert core(H,Q(64,1000*n))[0]>(475000000 if n==64 else 2945000000)
   assert cut+tail<Q('5e-16')
