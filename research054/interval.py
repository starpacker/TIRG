from mpmath import iv
iv.dps=42
R=iv.mpf
def phi(x):return iv.exp(-x*x/2)/iv.sqrt(2*iv.pi)
def low(x):return phi(x)*x/(1+x*x)
def up(x):return phi(x)/x
p=R('.000031')
a=1-p
n=393216
assert a**n+n*p*a**(n-1)+n*(n-1)//2*p**2*a**(n-2)+n*(n-1)*(n-2)//6*p**3*a**(n-3)<R('.002')
assert low(R('3.99'))>p and R('1.87')**4>R('12.2') and R('15.66')**4>60000
def H(lo,hi):
 w=iv.sqrt(iv.sqrt(10**7*R('.94')*lo/64))
 z=R('3.99')+(w-R('15.66'))/R('1.87')
 assert z>R('3.99')
 c=R('1.87')/(w*z)
 r=R(94)/6*4*(c+3*c**2+6*c**3+6*c**4)*up(z)
 y=z-R('.35')
 while not low(y)>r:y-=R('.01')
 v=y-iv.sqrt(2*hi)
 assert v>0
 return up(v)
l=R('.41')
total=R(0)
for i,(a,b,N) in enumerate([(l,R('1.5'),200),(R('1.5'),R(4),100),(R(4),R('38.4'),100)]):
 h=(b-a)/N
 if i==0:p=H(a,a+h)
 for k in range(N):total+=h*H(a+k*h,a+(k+1)*h)
r=R('3.99')+(iv.sqrt(iv.sqrt(6000000))-R('15.66'))/R('1.87')
assert 113*up(r)<low(R(21))
assert up(21-iv.sqrt(R('76.8')))<iv.exp(-60)
assert 128*iv.exp(-60)*300*R('1.079')**64<R('1e-18')
z=R('3.4')
v=(z-2*l)/iv.sqrt(2*l)
c=z*(iv.exp(z/2)+1)/(iv.exp(z/2)-1)
tail=2*iv.sqrt(2*l)*phi(v)/(1+v*v)
ans=c*R('.008994')+3*total+R('1e-18')+iv.sqrt(2*p*(total+R('1e-18')))+tail
print('p',p,'integral',total,'ratio',c,'normal',tail,'KL',ans)
assert ans<R('.0481')
