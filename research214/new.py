from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
exec((root/'research136/newclock.py').read_text().split("src=(old/'clock.py')")[0].replace("old=here.parent/'research132'","old=root/'research132'"))
from math import factorial
k0=R(123)/2
q=k0*(k0+1)
# coefficients multiplying exp(-s) sqrt(s/pi)
v=R(2)
w=[]
for j in range(63):
 w.append(v)
 v=v/(R(j)+R('1.5'))
def half(x,b):
 a=R('1e-7')*x*x
 s=iv.sqrt(b/a)/2
 t=w[60]
 for i in range(59,-1,-1):t=t*s+w[i]
 c=4*a*q-b
 er=c*R([(1/(s+R('.5'))).a,(1/s).b])
 return iv.sqrt(s/iv.pi)*iv.exp(-s)*(er+c*t+4*a*q*s**61*(w[61]+s*w[62]))
# replace the angular upper bounds only on intervals above the 1.38 anchor
def radius():
 data=radial.data
 levels=[round(100*float(x.mid)) for x,p in data]
 assert levels==list(range(100,181))+list(range(182,231,2))+list(range(235,351,5))
 assert low(R('4.06'))>upper(0,'0.000023794003734098134')
 den={}
 for j in range(74,119):
  u=R(j)**2/200
  den[j]=iv.exp(-u)*sum(u**i/factorial(i) for i in range(61))
 out=[]
 for i,m,(x,p) in zip([0]+levels,levels,data):
  if 138<=i<328:
   d=dist(R(i)/100,R('1.38'))
   for j,D in den.items():
    if m*j*j<=2000000:
     p=min(p,up(R('4.06')+d*j/10)/D)
  out.append((x,p))
 return out
radial.data=radius()

radial.cost=half
if __name__=='__main__':
 for i in [400,420,580]:
  print(i,excess(i),flush=True)
 src=(old/'clock.py').read_text().replace('here/','Path(__file__).parent/')
 exec(src)
