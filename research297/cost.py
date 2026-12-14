from pathlib import Path
import sys,math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research214'))
from new import radial,R,iv
fac=math.factorial
import csv
from new import upper,root
U=[upper(int(k),s) for i,k,s in csv.reader(open(root/'research132/counts.csv'))]
def moment(n):
 v=[x**n for x,p in radial.data]
 y=v[0]+sum(p*(b-a) for (_,p),a,b in zip(radial.data[1:],v,v[1:]))
 z=y*math.prod(range(123,123+2*n,2))
 for i,((x,_),(b,p)) in enumerate(zip(radial.data,radial.data[1:])):
  if p.a!=U[min(i,80)].a or p.b!=U[min(i,80)].b:z+=U[min(i,80)]*200**n*(1-(x/b)**n)
 return z*R("2e-7")**(n//2)
def herm(j):
 return sum(math.comb(j,r)**4*fac(r)**2*fac(2*j-2*r) for r in range(j+1))
for p in [2,4]:
 for k in range(1,11):
  x=R('.128')
  rat=(p-1)*x/(k+1)
  norm=R(fac(k)) if p==2 else iv.sqrt(R(herm(k)))
  f=moment(p*k)**(1/R(p))
  val=f*(iv.sqrt(norm)/fac(k)+rat/(1-rat)*iv.sqrt(R(p-1)**k/fac(k)))
  print(p,k,val.b)
