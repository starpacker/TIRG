"""Directed interval check. Does not import an optimizer or any realization."""
from pathlib import Path
from mpmath import iv
iv.dps=42
R=iv.mpf
sq=iv.sqrt
z=R(0)
radii=[110,124,133]
degrees=[9_100_000,34_000_000,28_500_000]
def acosh(x):return iv.log(x+sq(x*x-1))
def shape(t,a=133):
 terms=[(r,k) for r,k in zip(radii,degrees) if r<=a]
 return sum(2*k*acosh(t/r) for r,k in terms),sum(2*k/sq(t*t-r*r) for r,k in terms)
def plane(a,b,i,t,u,v,l):
 assert R(0)<=l<1 and i in (0,1,2)
 w=1/R(24000)-R('.5')/(a*a)
 v*=10**6
 f,df=shape(t,a)
 j=max(z,R('.00025')*t**3-R('.999')*t-u+w*v)
 q=max(z,R('.00025')*t**3-R('1.954')*t-R('.0000305')*v)
 y=R('.0625')*t**4+23*t*t
 A=250*j*j+y+a*v/24-u**4/24-41*u*u
 P=(y+a*v/24 if i==0 else (410*max(z,u-119)**3 if i==1 else R('.999')*u**4/24))
 dp=(z if i==0 else (1230*max(z,u-119)**2 if i==1 else R('.999')*u**3/6))
 g=R('.9999')*l
 val=P+g*(A-R('.0908')**2*u**4/(1-l))+250*q*q-f
 dt=(t**3/4+46*t)*(1 if i==0 else g)+g*500*j*(R('.00075')*t*t-R('.999'))+500*q*(R('.00075')*t*t-R('1.954'))-df
 du=(dp+g*(-500*j-u**3/6-82*u-4*R('.0908')**2*u**3/(1-l)))/(4*u**3)
 dv=(a/R(24) if i==0 else g*(500*j*w+a/R(24)))-500*R('.0000305')*q
 assert i or l==0
 return val+(R([a,b])-t)*dt+(R([0,240**4])-u**4)*du+(R([0,20*150**3])-v)*dv
def negative():
 # A quadratic ratio for the e projection
 r=R('.0305')
 A=r*(1+1/R(44))
 B=-4*r-1/R(6)
 C=6*r+R('.5')-R('1.17')*sq(R(2))/110
 assert 4*A*C>B*B
 # w(R)=(1.5+R)/p >= 1.5+.25R
 # For R<=.5: multiply through by p<=sqrt(1+R), square, obtain R^2 (3-R)/16.
 # For R>=.5: p<=(1.5+R)^(.25), concavity allows endpoint checks.
 for v in [R('.5'),R(20)]:
  assert (R('1.5')+v)**3>(R('1.5')+v/4)**4
 # B'(t)>=500t(.00025t^2-1.954), polynomial in t^2
 c=R('.0002475'); b=R('2.66'); x=R(110)**2
 assert (c*x-b)*(3*c*x-b)>R('.00025')*x-R('1.954') and 6*c*c*x-4*c*b>R('.00025')
 # Exponential moment ledger
 assert R('5.74')*sq(R('.001'))/2<R('.0908')
 assert 3+64*(501+R('61.5')*iv.log(10000))<70000
 assert R('61.5')*iv.log(10000)<570
 # tail branch u>=240
 assert 250*(R(240)/6000-R('1.999')/240)**2-41/R(240)**2>(R('.0908')+R('.21'))**2
 assert R('.9999')*R('.21')**2>1/R(24)
 assert R('.0001')*shape(R(150))[0]<9000
 assert shape(R(150))[0]<87000000
 assert 410*(R(160)-119)**3>R('.999')*160**4/24 and 145**4*R('1.5')>160**4
 assert R('.999')*110**4*R('21.5')/24>130000000
 rows=Path(__file__).with_name('planes.txt').read_text().splitlines()
 cuts=[110,114,118,124,126,128,130,133,137,141,150]
 expected=[(a,b,i) for a,b in zip(cuts,cuts[1:]) for i in range(3)]
 assert len(rows)==len(expected)
 for (a,b,i),row in zip(expected,rows):
  ls=row.split()
  assert tuple(map(int,ls[:3]))==(a,b,i)
  val=plane(a,b,i,*map(R,ls[3:]))
  print('negative',a,b,i,int(val.a))
  assert val>(200000 if i==0 else 77000)
 # For t>=150, minimize the radial envelope in w=t^3 R, ignoring w>=0.
 m=R('.0000305')
 d=R('.999')/24
 A=R('1.5')*d+d*R('.00025')/m
 B=d*R('1.954')/m+d*d/(1000*m*m)
 x=R(150);f,df=shape(x)
 assert A*x**4-B*x**2-f>15000000 and 4*A*x**3-2*B*x-df>0 and 6*A*x*x>B
 assert 110**2<iv.exp(10)
def positive():
 t=R('137.5');a=R('.1');u=R('.98575');h=R('.001')
 C=a**3/6+a*u*u/2
 E=u*a*a/2+u**3/4
 f=45*u*u
 W=a**4+6*a*a*u*u+R('1.5')*u**4
 q=(h*C-R('.999')*a/t**2)**2+(h*E-(1+R('.954')*u)/t**2)**2
 F=250*q*t**6+W*t**4/24+(a*a/2+23*u*u)*t*t
 D0=250*t*t*((R('.00025')*t**2-R('.954')-u)**2+a*a)+R('.0625')*t**4+23*t*t
 gain=R('.01')*t**4*f*(h*C*t-a/t)-R('1e-7')*f*f*t**4
 v=shape(t)[0]+gain
 print('positive before overhead',v-F,v-D0)
 assert min(v-F,v-D0)>180000
 assert u*t>135 and t*t*(1-u*u)>10 and a*a+u*u<1
 assert 250*(R('.0002475')*135**3-R('2.66')*135)**2>100000
 assert (246*14+12)*iv.log(10)+62*iv.log(2*iv.pi)+500<10000
def inverse():
 assert 135**4*R('1.5')>149**4
 assert 410*(149-119)**3>11000000 and R('.999')*149**4/24>11000000
 for i,x in enumerate([R('196.5'),R('196.5'),R('225.84')]):
  v=R('.000224')
  f,d=shape(x)
  L=2*d+4
  bound=2*f-2*d*x+L*L*v/(16*R('.999'))
  if i==0:bound+=135*L
  elif i==1:bound+=145*L+70000+iv.log(5)-11000000
  else:
   a=R('.999')/16
   bound+=3*L*(L/(4*a))**(1/R(3))/4+70000+iv.log(5)
  print('inverse',i,bound)
  assert bound<239000000
 assert iv.log(12*10**12)<40
if __name__=='__main__':
 negative()
 positive()
 inverse()
