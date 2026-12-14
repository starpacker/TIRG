from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research309/average.py').read_text().split('for n in')[0])
from new import low,up
exec((root/'research276/sturm.py').read_text().split('for n in')[0])
iv.dps=35
def price(r,t):
 l=100;h=25000
 while h>l+1:
  i=(l+h)//2
  if low(R(i)/1000)>r/2:l=i
  else:h=i
 z=R(l)/1000
 b=iv.sqrt(2*t)
 assert low(z)>r/2 and z>b
 return up(z-b)+up(z+b)
F=1200
a=R('1e-7')*F*F
p=min(64*radial.excess(i)/(a-R(i)/100000) for i in [11520,12960,13680,13968])
print('field',p.b)
costs=[]
for j in range(60,121,5):
 t=R(j)/10
 r=radial.excess(146*j)/(t/64-R(146*j)/100000)
 costs.append(price(r,t)+price(p,t))
 print(j,costs[-1].b)
for n in [6,8,10,12]:
 test(n,537)
 j=n+1
 C=1/(2*iv.sqrt(math.factorial(j)*(1-2*a/(j+1))))
 early=64*C*(moment(j)+R('.422')*iv.sqrt(moment(2*j)))
 late=64*C*iv.sqrt(2*a)**j*R('1.43e-10')
 print('TV',n,early.b,late.b,(early+late+min(costs)).b)
