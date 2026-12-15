"""Stopped odd residual via scalar moment layers. No simulation."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'goal03r2'))
from marginal import probs,R,iv
from math import comb
iv.dps=40
m=R('.001771');s=R('2.413e-7')
def moment(t,p):
 return sum((-1)**(p-i)*comb(p,i)*sum(comb(i,j)*iv.exp(((2*j-i)**2-i)*t) for j in range(i+1))/2**i for i in range(p+1))
import csv,bisect
tab={int(k):R(int(v))/10**36 for k,v in csv.reader(open(root/'research338/excess.csv'))}
grid=sorted(tab)
def prob(t):
 r=R(1)
 if t>64*m:r=min(r,4096*s/(4096*s+(t-64*m)**2))
 if t>R('.256'):
  j=bisect.bisect_right(grid,int(float(t.a)*1562.5))-1
  for k in grid[max(0,j-50):j+1:2]:
   if t>k*R('.00064'):r=min(r,tab[k]/(t-k*R('.00064')))
 for k in range(8,31,2):
  if t>=R(k)/10:r=min(r,probs[k])
 return r
from scipy.special import ndtri
def normal(x,n):
 # n even lower, odd upper for positive x
 assert x>0
 a=R(0)
 for j in range(n-1,0,-1):a=j/(x+a)
 return iv.exp(-x*x/2)/(iv.sqrt(2*iv.pi)*(x+a))
def tail(t,r):
 # normal quantile proposal only. Failure reverts to unconditional bound
 sig=iv.sqrt(2*t)
 z=R(str(-ndtri(float(r.b)/2)-.002))
 if not z>2*sig or not 2*normal(z,10)>r:return moment(t,2)
 if not (iv.exp(z*sig)+iv.exp(-z*sig))/2>2*iv.exp(t)-1:return moment(t,2)
 def pair(i,n):return normal(z-i*sig,n)+normal(z+i*sig,n)
 ans=iv.exp(2*t)*pair(2,11)/2+(1+iv.exp(-2*t)/2)*pair(0,11)-2*pair(1,10)
 assert ans>0
 return ans
def layers():
 z=R(0)
 for j in range(1000):
  t=R(j)/1000
  r=prob(t)
  h=t+R('.001')
  v=min(moment(h,2),iv.sqrt(moment(h,4)*r),tail(h,r))
  z+=v/500
  if j in (149,249,499,799,999,1999,2999):print(j+1,float(iv.sqrt(z).b))
 return iv.sqrt(z)
if __name__=='__main__':
 d=layers()
 print(d, d*iv.sqrt(128*m))
