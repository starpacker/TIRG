from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'research214'))
from new import radial,R,iv,up,low
def thresholds():
 for j in range(10,410,2):
  t=R(j)/100
  k=max(400,int(j*15.625*(.78 if j<30 else .915)))
  r=R(1) if t/64<=R(k)/100000 else min(R(1),radial.excess(k)/(t/64-R(k)/100000))
  assert r>0 and r<=1
  lo,hi=0,15000
  while hi>lo+1:
   m=(hi+lo)//2
   if low(R(m)/1000)>r/2:lo=m
   else:hi=m
  yield t,r,R(lo)/1000
def compute(limit):
 data=list(thresholds())[:limit]
 for size in [16,32,48,64]:
  a=R(size)/64
  e=(iv.exp(a/5)+iv.exp(-a/5))/2-1
  o=(iv.exp(a/5)-iv.exp(-a/5))/2
  for t,r,z in data:
   l=t*a
   h=l+a/50
   f=iv.exp(2*h)
   mean=2*iv.sqrt(2*h)
   big=f
   if z>mean:big=min(f,f*(up(z-mean)+up(z+mean)))
   e+=2*a/50*min((f-1/f)/2,big/2)
   o+=2*a/50*min((f+1/f)/2,(big+r*iv.exp(-2*l))/2)
  print(size,iv.sqrt(e).b,iv.sqrt(o).b)
if __name__=='__main__':
 for limit in (145,200):compute(limit)
