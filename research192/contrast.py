from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research181/stein.py').read_text()
s=s.replace('r=F(0);','cross=F(0);r=F(0);').replace('r+=h;t+=h*w*w','r+=h;t+=h*w*w;cross+=h*w')
s=s.split(" print('Y2'")[0]+'''
 bound=(lo-(float(cross)+math.sqrt(float(r*t)))/12)/(q(a)+1.685)
 print('mixed, Y, total',bound,float(Y),bound+float(Y))
 def check(B):
  u=12*(lo-(q(a)+F('1.685'))*B)-cross
  assert u>0 and u*u>r*t
 b0=[38,42,32][j]
 check(b0)
 assert Y>=[122,83,29][j]
'''
exec(s)
from fractions import Fraction as Q
v=list(map(Q,['.000748','.000439','.000224']))
w=[2/(x*(Q(1,q)+x/5)) for x,q in zip(v,[10,19,46])]
d=[38,42,32];y=[122,83,29]
c=2*Q(7,8)**2*Q(10,256)/50**4
def L(u):return c*sum(a*(b+u*z)**2 for a,b,z in zip(w,y,d))
print('projected',float(L(1)),float(L(Q(111,112))),float(L(1)-L(Q(111,112))))
assert L(1)>L(Q(111,112))
s=(root/'research168/cubic.py').read_text().replace('H/2','H/6')
exec(s)
assert R('.275')**2+tensor(0)/6<R('23.68')**2
assert R('27.275')**2+tensor(4)/6<R('34.15')**2
assert R('23.68')**2+R('34.15')**2<R('41.56')**2
assert R('.000005')*42*S<R('.000083')
