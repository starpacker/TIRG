from math import sqrt,exp
for H in [100,150,200,250,300,400,500,600,800,1000,1200]:
 for h in [.001,.0005]:
  l=(24*H)**.25
  M=82+3.36*l*l
  G=sqrt(164*H)+2.59*l**3/6
  F=.14*H
  d=h*(G+F)
  v=246*h
  a=v*l/4*(d+h*G)+h/4*((sqrt(2*h*(640**2+6495*l*l+30.75*l**4))+sqrt(15*v**3)/6)**2+.75*l*l*v*v)
  j=sqrt(M)*h*F/2+.791*d**2
  L=j*j/(2-h*M)
  print(H,h,G,d,a,L,exp(-L-a)/2)
