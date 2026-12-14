from mpmath import iv
R=iv.mpf
iv.dps=30
S=[(8,8.278),(12,12.722),(16,17.397),(20,22.321),(24,27.53),(28,33.056),(32,38.925),(36,45.2),(40,51.964),(50,71.205),(60,95.324)]
def px(x):
 return iv.exp(min(R(str(L))-R(b)*x/200 for b,L in S))
def py(y):
 u=(1-R(126)/y)/2
 return (4392+(244*u)**2)*iv.exp(-u*y-63*iv.log(1-2*u))
def factor(z):
 return 1875/(1875-R('.882')*z)
xmax=340
ymax=244
tail=(R('3.76')*xmax+122)**2*(px(xmax)+iv.exp(61*iv.log(R(ymax)/122)+(122-ymax)/2))
U=R(4392)
for i in range(0,xmax+ymax,2):
 v=R(4392)
 for y in range(128,min(i-180,ymax)+1,2):
  z=py(y)+(R('3.76')*y+122)**2*px(i-y)
  if z<v:v=z
 U+=v*(factor(i+2)-factor(i))
print(U,tail,(U+tail)*16/2500000)
assert (U+tail)*16/2500000<R('.035448')
