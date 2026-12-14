from mpmath import iv
iv.dps=30
R=iv.mpf
m=1/R(46)+R('.000224')
e=R('.371')
loss=R('1.47e-10')
for i in range(90,131):
 b=R(i)/100
 z=iv.exp(-b/m)
 cost=2*m*(z+e*iv.sqrt(2*z))+2*b*loss
 den=(2+e*iv.sqrt(24))*m**2+b*b*loss
 if i==110:
  print(b,cost,den)
  assert cost<R('3.24e-10') and den<R('.001842')
