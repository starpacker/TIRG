# Piecewise linear supersolution, endpoint tests by interval arithmetic
from mpmath import iv
iv.dps=38
R=iv.mpf
a=R(0);b=R('.4');r=R(0);j=20
step=R('.00002')
def tangent(x,y):
 w=R('.9352')*y-y*y
 return -2*(x-x*x-j*j*w),-2*(y+R('.9514')*x-2*x*y+2*j*w)
for n in range(5000):
 s,t=tangent(a,b)
 aa=a+step*(s+R('.5'))
 bb=max(R(0),b+step*(t+R('.04')))
 u,v=tangent(aa,bb)
 assert (aa-a)/step>max(s,u)
 assert (bb-b)/step>max(t,v)
 assert b>=bb and aa>=0
 r+=step*max(122*a+6372*b,122*aa+6372*bb)
 a,b=aa,bb
 if b==0:break
assert b==0 and a<R('9.5626')
L=r-61*iv.log(1-a/R('9.5626'))
print(n,a,L)
assert L<R('66.717')
for x in [392,394,396,398]:
 y=214
 V=R('.441')*(iv.sqrt(R(x))+iv.sqrt(R(y)))**2
 d=(R('3.76')*x+122)**2*(iv.exp(L-R('.2')*x)+iv.exp(61*iv.log(R(y)/122)-R(y-122)/2))
 value=R('.016')*(4392/(2500-V/R('.75'))+d/2500)
 print(x,V,d,value)
V=R('.441')*(iv.sqrt(R(392))+iv.sqrt(R(214)))**2
D=(R('3.76')*392+122)**2*(iv.exp(R('66.717')-R('.2')*392)+iv.exp(61*iv.log(R(214)/122)-46))
assert R('.016')*(4392/(2500-V/R('.75'))+D/2500)<R('.039244')
