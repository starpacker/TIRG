from pathlib import Path
import math
root=Path(__file__).resolve().parents[1]
s=(root/'research198/disc.py').read_text().split("p=loss")[0]
exec(s)
c,d,y,r,u,Q=map(R,['.316','.783','.0311','.0638','.000805','.07525'])
X,Y=map(R,['.052433','.015854'])
a=X/64+R('.00115')**2
p=64*h*d
k=(1-r-g)*R('.006361')
D=4*(3*g-1)-1/c-1/d
assert D>0
l=1-2*c*r/(1+2*c)
assert l/10<g-r
assert c*r*r/(1+2*c)+(l**4/12+1/R(2970)-Q)/100<u
assert R('.5')+c<Q*16
def test(x):
 left=0;right=min(1.,x)
 for j in range(34):
  t=(left+right)/2
  z=max(0,t-.72+.0638)
  if math.atanh(t)-x+.632*(t-.9362*x)+64*1.061*.783*(2*(.052433/64+.00115**2)*z+8*.0311*z**3)>0:right=t
  else:left=t
 return R(str(left))
for j in range(1901):
 x=R('.1')*R('1.002')**j
 t=test(float(x.b))
 assert t<=x and t>=0 and t<1
 z=max(R(0),t-g+r)
 F=x*x/2-t*x+((1+t)*iv.log(1+t)+(1-t)*iv.log(1-t))/2+c*(t-(1-r)*x)**2+p*(a*z*z+2*y*z**4)
 assert F<u*x*x+R('.07524')*x**4,(x,F)
assert x>4
assert (2*u*100+12*Q*R('1.002')**2)*R('.002')**2/8<R('.00001')
def improved(S):
 return (Q*Y+u*X+p*2*R('2.995e-8')/(4*y)+k*k/D+R('.000001176')+iv.sqrt(X)*R('.000083')+64*(g*R(S)+R('201e-9')))/(1-iv.exp(-L))
print(improved('.000034275'))
