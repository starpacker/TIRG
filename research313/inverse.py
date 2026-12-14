from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research297/cost.py').read_text().split('def herm')[0])
for k in [1,2,3]:
 b=R('3.1')
 p=R(1)
 for j in range(1,13):
  p+=moment(2*j)*(32*k)**j/fac(j)
  z=p+iv.exp(k*b)*moment(2*j+2)*(32*k)**(j+1)/fac(j+1)
  z+=(k+1)*iv.exp(k*b)*moment(2*j+2)*(32/b)**(j+1)
  if j in [5,9,12]:print(k,j,z.b)
