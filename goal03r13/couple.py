"""Optimal coupling: exact tail and elliptical projection."""
from exact import *
def lattice():
 def at(k):return sum(t*t for t in k)
 def pair(k,i):return tuple(t-s for t,s in zip(k,i))
 def plus(i,j):return tuple(t+s for t,s in zip(i,j))
 def diff(i,j):return tuple(t-s for t,s in zip(i,j))
 ordinary=refined=F()
 for k,v in K.items():
  if not v:continue
  a=c=F()
  for i,u in K.items():
   j=pair(k,i)
   if j not in K:continue
   a+=F(2*v,u+K[j])
   if u*K[j]:
    d=1 if K.get(diff(i,j),0) else 2
    c+=F(v,d*u*K[j])
  ordinary=max(ordinary,a);refined=max(refined,c)
 assert ordinary<80 and refined<F('1.529')**2
 print('convolution costs',float(ordinary),float(refined))
def gamma_tail(H):
 v=81/(81+r)
 u=H*H/(2*v)
 # E[(G-u)_+^2] for integer shape 61 and unit exponential scale.
 p=F(1)
 terms=[p]
 for j in range(1,300):
  p*=u/j;terms.append(p)
 def upper(n):return sum(terms[:n])
 z=(61*62*upper(63)-122*u*upper(62)+u*u*upper(61))/sum(terms)
 assert z>0
 return z*v*v/(H*H)
def check(H,beta,u=F('.2125'),v=F('.3662')):
 H=F(H);beta=F(beta)
 e=F('15.552')*gamma_tail(H)/beta
 # a^2 - 2 h a t + c t^2 <= u a + v t + e
 h=H/50
 c=1-H*F('1.529')/50-F('.0486')/(1-beta)
 det=c-h*h
 assert det>0
 z0=(c*u+h*v)/(2*det)
 z1=(h*u+v)/(2*det)
 radius=e+(u*z0+v*z1)/2
 def proj(x,y):
  # upper of x*a+y*t
  from math import isqrt
  t2=radius*(c*x*x+2*h*x*y+y*y)/det
  return x*z0+y*z1+F(isqrt(int(t2*10**20))+1,10**10)
 p,t=proj(1,0),proj(0,1)
 print('cap, beta, tail, d0, grad',float(H),float(beta),float(e),float(p),float(t))
 return p,t,proj
if __name__=='__main__':
 lattice()
 for H in ['12.5','13','13.1','13.2','13.5','14']:
  p,t,P=check(H,'.1')
