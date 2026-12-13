from pathlib import Path
from math import factorial
root=Path(__file__).resolve().parents[1]
exec((root/'research054/interval.py').read_text().split("l=R('.41')")[0])
for L in ['.45','.6','.8','1','1.25','1.5','2','2.5','3','4','5','6','7','8','10','12','16']:
 l=R(L)
 prob=H(l,l)
 row=[]
 for k in range(2,160,2):
  if 2*l>=k+3:continue
  rem=iv.sqrt((2*l)**(k+2)/factorial(k+2)/(1-(2*l)**2/((k+3)*(k+4))))
  if rem<prob:
   print(L,k,float(prob.b),float(rem.b),float((prob+rem).b))
   break
