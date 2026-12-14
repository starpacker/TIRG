from mpmath import iv
iv.dps=35
R=iv.mpf
sqrt=iv.sqrt
exp=iv.exp
def phi(x): return exp(-x*x/2)/sqrt(2*iv.pi)
def upper(x):
 assert x>0
 return phi(x)/x
def lower(x):return phi(x)*x/(1+x*x)
def dev(t):return (sqrt(sqrt(t*10**7/64))-R('12.4'))/R('1.87')
def prob(t):return 113*exp(-dev(t)**2/2)
T=R('57.6')
assert 113*exp(R('2.18')-R(10**4)/24)<lower(R(27))
assert prob(T)<lower(R('22.2'))
delta=upper(R('22.2')-sqrt(2*T))+upper(R(27)-sqrt(2*T))
print('delta',delta)
assert delta<exp(-68)
l=R('7.6')
z=R(45)
total=R(0)
for i in range(500):
 t=l+R(i)/10
 y=dev(t)-R(".25")
 while not lower(y)>prob(t):y-=R('.01')
 b=upper(y-sqrt(2*t))
 if not i:p=b
 total+=b/10
total+=delta*128*R('1e-7')*287**2*840**4+exp(-100)
v=(z-2*l)/sqrt(2*l)
tail=2*total+sqrt(2*p*total)+2*sqrt(2*l)*phi(v)/(1+v**2)
print('p,total,v,tail,extra',p,total,v,tail,exp(z)*delta)
assert tail+exp(z)*delta+100*delta<R('2.25e-10')
assert 113*exp(R('2.18')-R(9**4)/24)<lower(R('22.8'))
print('radius 9',upper(R('22.8')-sqrt(2*T))*exp(z))
assert tail+exp(z)*(delta+upper(R('22.8')-sqrt(2*T)))+R('1e-27')<R('2.25e-10')
