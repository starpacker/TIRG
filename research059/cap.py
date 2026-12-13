from mpmath import iv
iv.dps=40
Q=iv.mpf
for j in [2,3,4,5,6,8,10,12]:
 a=Q(j)/100
 w=iv.sqrt(iv.sqrt(a*10**7))
 for stat in [False,True]:
  z=(w-Q('12.62'))/Q('1.87') if not stat else Q('3.99')+(w-Q('15.66'))/Q('1.87')
  cost=(z*z/2-iv.log(64))
  if stat:cost+=iv.log(z*iv.sqrt(2*iv.pi))
  assert cost>64*a
  err=iv.exp(-(iv.sqrt(cost)-iv.sqrt(64*a))**2)
  print(j,stat,float(err.b),float(iv.exp(62*a).b))
