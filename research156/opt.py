from math import sqrt,exp,log
for l,c,U,H in [(.35,.372,3647,29039),(.45,.373,3833,31374),(.55,.403,4020,33914)]:
 def bound(x,y,p):
  T=2500*l
  V=c*(sqrt(x)+sqrt(y))**2
  M=T-V-2*p*sqrt(c*9/64)
  if M<=0:return 1
  tail=(3.76*x+122)**2*(exp(51.964-.2*x)+exp(61*log(y/122)-(y-122)/2))
  exc=V/(T-V)*8*32*H*p**2/(p**2-U)**2
  return (U+tail+4*H/M+exc)*.016/2500
 print(min((bound(x,y,p),x,y,p) for x in range(300,350,2) for y in range(198,246,2) for p in range(200,700,5)))
