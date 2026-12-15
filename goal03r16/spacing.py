"""Conditional five-frame, very small-spacing theorem. No change to camera."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import numpy as np
def root(x):
 a=x*10**24
 return F(isqrt(a.numerator//a.denominator)+1,10**12)
def moments(n=14):
 m={0:F(1),1:F('4.313')}
 for i in range(3,n+2,2):
  m[i]=m[i-2]*(123+2*(i-2))/F('.16')
  m[i-1]=root(m[i]*m[i-2])
 return m
M=moments()
def lift(n):
 d={n:F(1)}
 for step in range(5):
  z={}
  for i,x in d.items():
   def push(k,a):
    if a:z[k]=z.get(k,F())+a*x
   push(i-2,i*(i-1)*root(F(123)))
   push(i,i*82)
   push(i+1,i*F(81,50)*root(F(123)))
   push(i+2,i*F(123,6))
  d=z
 return sum(x*root(M[i]) for i,x in d.items())
def check():
 coeff=[F(i,12) for i in (-104,114,-56,11)]
 def num(n):return sum(c*j**n for j,c in enumerate(coeff,1))
 assert [num(i) for i in range(6)]==[F(-35,12),0,2,0,0,100]
 assert 12+4*num(0)>0 and 11*16>=56
 w=sum(map(abs,coeff))
 assert max(np.load(Path(__file__).resolve().parents[1]/'out/steady/anchor.npz')['var'])<.001
 for name,a,b,gain,curve in [('A',2,2,4,F('.00003')),('B',1,2,1,F('.15085'))]:
  rem=F(5,6)*gain*(lift(a)*root(M[b])+lift(b)*root(M[a]))
  n=a+b
  var=(2*gain*w)**2*2**(2*n-1)*(M[n]+24*F('.001')**n)
  step=F('2.9e-9') if name=='A' else F('1.6e-7')
  assert rem*step**3<curve/2
  coeffKL=curve**2/(2*var)
  print(name,'curvature floor, remainder coefficient, frozen price, h, second moment, KL/h^4 lower')
  print(*(float(x) for x in (curve,rem,rem*F('.004')**3,step,var,coeffKL)))
if __name__=='__main__':check()
