import math as m
r=2/3
for a in [.2,.3,.4,.5,.6]:
 t=875*(1-2*r*a)/(1-2*r*a+r*a*a)
 V=.372*(m.sqrt(324)+m.sqrt(218))**2
 def cost(p):
  M=t-V-2*p*m.sqrt(.372*9/64)
  if M<=0:return 100
  return (3647+11+4*29039/M+V/(t-V)*256*29039*p*p/(p*p-3647)**2)/2500
 y,p=min((cost(p),p) for p in range(110,500))
 z=y*(1-2*r*a+r*a*a)
 print(a,t,y,p,z)
