from pathlib import Path
from mpmath import iv
from math import comb
root=Path(__file__).resolve().parents[1]
iv.dps=110
Q=iv.mpf
def risk(delta,N):
 t=-iv.log(1-delta)
 for n in N:
  term=iv.atan2(8,1);s=term
  for j in range(1,n+1):
   term=Q(8)**(2*j-1)/(2*j-1)-term
   s+=comb(n,j)*(1-iv.exp(t))**j*term
  ans=s*iv.exp(-n*t)/iv.pi
  print(n,ans)
loss=Q('1.036')*(Q('.001556')+Q('.037261')**2/8+64*Q('.000061077'))
print(loss)
risk(loss,[58,60,62])
s=(root/'research030/independent.py').read_text().split('iv.dps=100')[1].split("t=Q('.001642')")[0]
exec(s.replace('.000466','.00046562').replace('3.8e-8','3.073e-8'))
risk(1-iv.exp(-delta),[224,226,228,230,232])
