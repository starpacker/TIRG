"""Contraction deficit of the sufficient sign statistic across the startup.
All checks use rational arithmetic. Negative exponents use Taylor LOWER bounds."""
exec(open('wing.py').read().split('n=48;')[0])
def down(x):
 assert 0<=x<=2
 return sum((-x)**k/factorial(k) for k in range(16))
alpha=F('.00028');l=16
r=upper(10**7*alpha)/F('1.8')
p=exp(T*T/8)[1]*r**61/factorial(61)/(1-r/62)/exp(r)[0]
assert p<F('.00000211')
Y=F(0);I=F(0);J=F(0);loss=F(0)
d=F('.004')
def harm(g):return d*g/(d+g)
for j in range(49):
 rho=1 if j<2 else F(27,32) if j<4 else F('.822') if j<12 else F('.816')
 # moments of W=(s-s')^2/2, L-L'
 b=2*j*mu*(1-rho)
 a=max(0,b-2*upper(p*Y))
 if a:
  # weighted mean of max(L,L')
  pen=j*m+j*upper(w)*upper(upper(8*Y))/root(a)
  weighted=a*down(pen)
  gap=root(weighted)-j*upper(v)
  assert gap>0
  Z=(F('.87')*gap)**2
 else: Z=F(0)
 if j<48:
  g=alpha/(1+2*alpha)
  I=(1-d)*I+harm(g)*Z
  J+=2*alpha*a
  X=2*j*m
  Y+=12*(m*X+upper(v*(Y-X*X))+m*m+v)
 else:
  g=(l*alpha-(l*alpha)**2/2)/4
  print('startup, central before overlap',float(I),float(harm(g)*Z))
  I=(1-d)*I+harm(g)*Z
  J+=2*l*alpha*a
 if j in [2,12,24,36,47,48]:print('length, weight, penalty, Z, cumulative, weak',j,*map(float,(a,pen,Z,I,J)))
print('combined',float(I),float(J))
assert I>F('.000045') and J>F('.00047')
assert F('.070385')-F('.000045')==F('.07034')
assert F('.081545')-F('.000045')==F('.0815')
