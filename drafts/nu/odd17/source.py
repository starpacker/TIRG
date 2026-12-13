exec(open('wing.py').read().split('n=48;')[0])
# norms are joint on state and spatial point unless specified.
h=F('.001')
Q=F
u=F('4.17');assert T<u
assert sum(qs)==6495
mlo=sum((q-1)/(q+T/2) for q in qs)/50
mhi=sum(F(q-1,q) for q in qs)/50
assert F('2.2598')<mlo<mhi<F('2.377')
def norm6(x):
 k=0;r=10**16
 while r-k>1:
  i=(k+r)//2
  if i**6<=x*10**72:k=i
  else:r=i
 return F(r,10**12)
x6=norm6(15*u**3)
g6=upper(5*(6495+123*x6*x6/2))
v=246*h
# J e = 1+ projection(y²)/2
j2=1+u+3*u*u/4
jJ=82*j2+F('3.36')*(u+3*u**2+15*u**3/4)
deltaJ=upper(jJ+123*u)
# reverse accepted endpoint y. displacement D=x-y=eta-hG_y.
q1=upper(8*h*h*123*u)
j4=6495+F(123,2)*upper(3)*u
g4=upper(3*j4)
q2=2*h*upper(2*h)*upper(upper(3)*u)*g4
q3=h*h*x6*g6**2
# spatial averages of eta³, eta² G, eta G², G³
c1=upper(15*v**2*(2*h))
c2=3*h*upper(v*v*(1+u/2)+8*h*h*123*(6495+123*u/2))
c3=3*h*h*upper(2*h)*g6*g6
c4=h**3*g6**3
da=(q1+q2+q3)/4+(c1+c2+c3+c4)/12+h*deltaJ/2
total=upper(1+u/2)+2*da
if __name__=='__main__':
 for key in 'T mlo mhi x6 g6 jJ deltaJ q1 q2 q3 c1 c2 c3 c4 da total'.split():print(key,float(globals()[key]))
