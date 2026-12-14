from mpmath import iv
iv.dps=32
R=iv.mpf
g,L,c,d,y,r=map(R,['.678','2.521','.341','1.027','.0278','.04265'])
h=R('1.061')
assert (iv.exp(R('.116'))-1)/R('.116')<h
for zz,s in [(R('.601'),R(31)/32),(R('.528'),R(4)/5)]:
 assert zz*L*(1+(2*L/(1-iv.exp(-L)))**(-s))<g*8/3
a=R('.0552')/64+R('.00115')**2
b=2*y
p=64*h*d
Q=R('.08104')
assert 1/R(12)+c*R('.25')**2/9-2*r*c*(1/R(3)-2*R('.25')**2/15)<Q
assert (R('.5')+c)/16+p*(a*(1-g+r)**2+b*(1-g+r)**4)/256<Q
for lo,hi,N in [(25,70,1200),(70,170,2400),(170,400,1500)]:
 x0=R(lo)/100;x1=R(hi)/100
 dx=(x1-x0)/N
 M=12*Q*x1**2+2*c*r*(2+2*x1)
 if lo>=70:M+=p*(4*a*(1-g+r)+8*b*(1-g+r)**3)
 for i in range(N+1):
  x=x0+dx*i
  u=iv.exp(x)
  t=(u-1/u)/(u+1/u)
  if hi==70:assert t<g-r
  z=max(R(0),t-g+r)
  val=x*x/2-iv.log((u+1/u)/2)+c*((x-t)**2-2*r*x*(x-t))+p*(a*z*z+b*z**4)
  assert val+M*dx**2/8<Q*x**4,(x,val,Q*x**4)
k=R('.000120')*(1+iv.sqrt(64*h*R('.116')))+(1-r-g)*R('.006361')
D=4*(3*g-1)-1/c-1/d
assert D>0
def loss(S,U):
 return (Q*R('.016990')+c*r*r*R('.055200')+p*2*R('2.995e-8')/(4*y)+k*k/D+R('.000001176')+iv.sqrt(R('.055200'))*R('.000120')+64*(g*R(S)+R(U)))/(1-iv.exp(-L))
print(loss('.000040614','88e-9'))
assert loss('.000040614','88e-9')<R('.003554')
