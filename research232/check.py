from pathlib import Path
import math
root=Path(__file__).resolve().parents[1]
s=(root/'research198/disc.py').read_text().split("p=loss")[0]
exec(s)
c,d,y,r,u,Q=map(R,['.3266','.80888','.03612','.07535','.001154','.07359'])
X,Y=map(R,['.052368','.013783'])
a=X/64+25*R('.00115')**2
p=32*h*d*R("1.04")
k=(1-r-g)*R('.006361')
D=4*(3*g-1)-1/c-1/d
assert D>0
l=1-2*c*r/(1+2*c)
assert l/20<g-r
assert c*r*r/(1+2*c)+(l**4/12+1/R(2970)-Q)/400<u
assert R('.5')+c<Q*16
def test(x):
 left=0;right=min(1.,x)
 for j in range(34):
  t=(left+right)/2
  z=max(0,t-.72+.07535)
  if math.atanh(t)-x+.6532*(t-.92465*x)+32*1.04*1.061*.80888*((2*(.052368/64+25*.00115**2)+8*.03612*(z*z+max(0,t-.72-.07535)**2))*(z+max(0,t-.72-.07535)))>0:right=t
  else:left=t
 return R(str(left))
for j in range(2250):
 x=R('.05')*R('1.002')**j
 t=test(float(x.b))
 assert t<=x and t>=0 and t<1
 z=max(R(0),t-g+r)
 zz=z*z+max(R(0),t-g-r)**2
 F=x*x/2-t*x+((1+t)*iv.log(1+t)+(1-t)*iv.log(1-t))/2+c*(t-(1-r)*x)**2+p*(a*zz+2*y*zz**2)
 assert F<u*x*x+R('.07358')*x**4,(x,F)
assert x>4
assert (2*u*400+12*Q*R('1.002')**2)*R('.002')**2/8<R('.00001')
def improved(S):
 return (Q*Y+u*X+p*2*R('1.949e-8')/(4*y)+k*k/D+R('.000001176')+iv.sqrt(X)*R('.000083')+64*(g*R(S)+R('201e-9')))/(1-iv.exp(-L))

print(improved('.000017416'))
assert improved('.000017416')<R('.001994')
exec((root/'research176/risk.py').read_text().split('if __name__')[0])
for j in range(176,180):
 print(j,(odd if j%2 else even)(j,1-R('.001994')))
exec((root/'research178/cert.py').read_text().split("if __name__")[0].replace("research136","research214"))
bound('.001994','2.1175','4.33670',294,'.08823',291,n=8192)


