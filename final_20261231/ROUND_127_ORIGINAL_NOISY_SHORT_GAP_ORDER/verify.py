# Deterministic independent replay using archived rational mean/Gram and exact calibration bytes.
import json,math,zipfile,struct
from fractions import Fraction as F
from pathlib import Path
root=Path('.')
j=json.loads((root/'goal03_dynamic/density_tri_variance/extended.json').read_text())
with zipfile.ZipFile(root/'out/steady/recovery012/anchor.npz') as z:
    b=z.read('var.npy');assert b[6]==1;h=struct.unpack_from('<H',b,8)[0]
    noise=[F.from_float(x) for x in struct.unpack_from('<3d',b,10+h)]
q=[F(x) for x in ['11.974','20.974','47.974']]
nu=[F(x) for x in ['.000747662','.000438392','.000223659']]
assert all(x<=y for x,y in zip(noise,nu)) and min(noise)>F('.0002236587')
u=[(sum(y*y for y in q)-x*sum(q))/(25*sum(q)) for x in q]
a=[F(0) for _ in j['powers']];c0=F(0)
for i in range(3):
    k,l=(i+1)%3,(i+2)%3;t=2*nu[i]*u[i]**2
    ix=[0,0,0];ix[k]=ix[l]=1;a[j['powers'].index(ix)]+=t
    ix=[0,0,0];ix[k]=1;a[j['powers'].index(ix)]+=t*nu[l]/5
    ix=[0,0,0];ix[l]=1;a[j['powers'].index(ix)]+=t*nu[k]/5
    c0+=t*nu[k]*nu[l]/25
mean=c0+sum(x*F(m) for x,m in zip(a,j['means']))
var=sum(x*y*F(j['gram'][i][k]) for i,x in enumerate(a) for k,y in enumerate(a) if x and y)
sc=10**19;r=var*sc**2;rootup=F(math.isqrt(r.numerator//r.denominator)+1,sc)
den=mean+F('.4251917227372341')*rootup
B=F('.00476343766')**2/den;A=F('.00193830056414917669444')/F('.0002236587')
assert den<F('.0000023567341481310') and B>F('9.627') and A<F('8.667') and B/A>F('1.110')
print('A upper',float(A),'B lower',float(B),'ratio',float(B/A),'five-frame',20*float(A),20*float(B))
