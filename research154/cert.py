from pathlib import Path
from itertools import product
from mpmath import iv
iv.dps=35
R=iv.mpf
t=[9*sum(i*i for i in x) for x in product(range(-3,4),repeat=3) if 0<sum(i*i for i in x)<=9]
ds=[3,6,9,12,15,20,25,30,40,50,60,80,100,150]
def data(c):
 b,a,*v=c
 assert len(v)==len(ds) and all(i>=0 for i in c)
 q={};f={}
 for j in set(t):
  e=[iv.exp(-R(j*d)/1000) for d in ds]
  w=q[j]=b*j+a+sum(y*(1-x) for y,x in zip(v,e))
  cost=R('.0324')*b*j*j+R('.0486')*a*j+R('.0006')*j*j*sum(y*(1+x) for y,x in zip(v,e))
  f[j]=2*(w*w+cost-w*(1+j))
 return q,f,sum(q[j] for j in t)
for B in [8,12,16,20,24,28,32,36,40,50,60]:
 rows=[list(map(R,line.split())) for line in Path(__file__).with_name(f'curve{B}.txt').read_text().splitlines()]
 assert rows[0][:2]==[0,R(B)/100] and all(u==0 for u in rows[0][2:])
 assert all(u==0 for u in rows[-1][1:2]+rows[-1][3:])
 r=R(0)
 time=R(0)
 for tau,*v in rows:
  q,f,z=data(v)
  if tau>0:
   dt=tau-time
   assert dt>0
   for j in q:
    u=(q[j]-prev[j])/dt
    assert u>f[j] and u>g[j]
   r+=dt*(z+zz)/2
  prev,g,zz,time=q,f,z,tau
 assert v[1]<R('9.5626')
 L=r-61*iv.log(1-v[1]/R('9.5626'))
 print(B,L)
 assert L<R(str(dict(zip([8,12,16,20,24,28,32,36,40,50,60],[8.278,12.722,17.397,22.321,27.53,33.056,38.925,45.2,51.964,71.205,95.324]))[B]))
