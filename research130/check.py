from mpmath import iv
iv.dps=36
R=iv.mpf
g,L,c,d,y=map(R,['.678','2.521','.322','1.43','.054'])
h=R('1.061')
assert (iv.exp(R('.116'))-1)/R('.116')<h
for zz,r in [(R('.601'),R(31)/32),(R('.528'),R(4)/5)]:
 assert zz*L*(1+(2*L/(1-iv.exp(-L)))**(-r))<g*8/3
a=R('2.08')*R('.000466')+26*R('.00115')**2
b=R('2.08')*y
p=64*h*d
Q=R('.08625')
assert 1/R(12)+c*R('.25')**2/9<Q
assert (R('.5')+c)/16+p*(a*(1-g)**2+b*(1-g)**4)/256<Q
for lo,hi,N in [(25,80,1000),(80,160,1500),(160,400,1200)]:
 x0=R(lo)/100;x1=R(hi)/100
 dx=(x1-x0)/N
 M=12*Q*x1**2
 if lo>=80:M+=p*(4*a*(1-g)+8*b*(1-g)**3)
 for i in range(N+1):
  x=x0+dx*i
  u=iv.exp(x)
  t=(u-1/u)/(u+1/u)
  if hi==80:assert t<g
  z=max(R(0),t-g)
  val=x*x/2-iv.log((u+1/u)/2)+c*(x-t)**2+p*(a*z*z+b*z**4)
  assert val+M*dx**2/8<Q*x**4,(x,val,Q*x**4)
k=R('.000322')*(1+iv.sqrt(64*h*R('.116')))+(1-g)*R('.006361')
D=4*(3*g-1)-1/c-1/d
assert D>0
loss=(Q*R('.01786')+p*R('2.08')*R('.000176')**2/(4*y)+k*k/D+R('.000001176')+iv.sqrt(R('.055764'))*R('.000322')+64*(g*R('.000061049')+R('28e-9')))/(1-iv.exp(-L))
print(loss)
assert loss<R('.004709')
