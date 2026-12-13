from math import sqrt
b=2.367
r=1.944
uc=.105
s=.421
H=b*b*s+uc+2*b*sqrt(uc*.04)
U=sqrt(uc)
def z(m,v):
 # Z^2 <=2 E f² |F|² <=2(var(f) m+ Z sqrt(v))
 return sqrt(v)+sqrt(v+2*m)
Z=z(uc*r,.623)
print(H,Z)
Zh=b*b*sqrt(2*s)+2*b*sqrt((s*s+2*s)**.5*(uc*uc+Z*Z)**.5)+Z
Zh=min(Zh,z(H*7.532,4.119))
print(Zh)
R=H*r+Zh*sqrt(.623)
c=.095
v=.0004**2*(32*123+48*123**2)
print('var C0²',v)
K=H*c+Zh*sqrt(v)
A=R+2*b*sqrt(uc*K)+b*b*uc
print('A',A,A*.016)
# term memory bound B and B*, Cauchy via time kernel
t=.016
m=7.532
v=4.119
hv=sqrt(H*m+Zh*sqrt(v))
# <w,P_s wR> = E w P_s w +4 E h v gradP_s w
# integral ||grad P_s(w)|| <= sqrt(v/(2es))
# integrated coefficient 1/4
mem=t*t/8*(m*m+v-(b*b-r)**2)+hv*sqrt(v/(2*2.718))*4/3*t**1.5
print(hv,mem,.016*A+mem)
