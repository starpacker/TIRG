"""Rational verification of a single-step fourth-energy barrier."""
from math import lcm,isqrt
from functools import lru_cache
N=1<<16
S=lcm(24000,4_000_000_000,144000,2500**2)*N**6
allow=500
cap=240*N
@lru_cache(None)
def barrier(x):
 return min(410*max(x-119*N,0)**3*(S//(N**3)),999*x**4*(S//(24000*N**4)),999*cap**4*(S//(24000*N**4)))
def prove(a,b,c,d,ray=False):
 amount=barrier(d)-barrier(a)-allow*S
 if amount<=0:return 1
 need=(amount*10000+9998)//9999
 d1=max(0,165*a**3-1_100_000*a*N*N-1_000_000*d*N*N)
 if not ray and d1*d1*(S//(4_000_000_000*N**6))>=need:return 1
 val=max(0,c**3-5994*c*N*N-6000*b*N*N)
 rev=val*val*(S//(144000*N**6))+(c**4-b**4-984*b*b*N*N)*(S//(24*N**4))
 fee=(227*b*b)**2*(S//(2500**2*N**4))
 if rev>=need+fee and (rev-need-fee)**2>=4*need*fee:return 1
 assert b-a>1 or d-c>1,(a/N,b/N,c/N,d/N,need/S,rev/S)
 if b-a>d-c:
  m=(a+b)//2
  return prove(a,m,c,d,ray)+prove(m,b,c,d,ray)
 m=(c+d)//2
 return prove(a,b,c,m)+prove(a,b,m,d)
if __name__=='__main__':
 print('cells',prove(0,cap,119*N,cap),'ray',prove(0,cap,cap,cap,True))
 print('cap',barrier(cap)/S)
