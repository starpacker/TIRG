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
F=1600
a=R('1e-7')*F*F
p=min(64*radial.excess(i)/(a-R(i)/100000) for i in [23040,24000,24576,25000])
print('field',p.b)
costs=[]
for j in range(110,221,5):
 t=R(j)/10
 r=radial.excess(146*j)/(t/64-R(146*j)/100000)
 costs.append(price(r,t)+price(p,t))
 print(j,costs[-1].b)
for n in [12,14,16,18,20]:
 test(n,716)
 j=n+1
 C=1/(2*iv.sqrt(math.factorial(j)*(1-2*a/(j+1))))
 early=64*C*(moment(j)+R('.422')*iv.sqrt(moment(2*j)))
 late=64*C*iv.sqrt(2*a)**j*price(radial.excess(11680)/(R(8)/64-R('0.11680')),R(8))
 mid=64*C*iv.exp(8)*iv.sqrt(moment(2*j))
 print('TV',n,(mid+late+min(costs)).b)
