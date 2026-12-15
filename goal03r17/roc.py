"""Original fixed-sign movies. Verify all selected hinges with interval arithmetic."""
import csv
from pathlib import Path
from math import sqrt
from mpmath import iv
import numpy as np
from scipy.special import ndtr,ndtri
root=Path(__file__).resolve().parents[1]
E={int(k):int(v) for k,v in csv.reader(open(root/'research338/excess.csv'))}
iv.dps=40
R=iv.mpf
def mills(x,n):
 z=R(0)
 for i in range(n,0,-1):z=i/(x+z)
 return iv.exp(-x**2/2)/iv.sqrt(2*iv.pi)/(x+z)
def up(x):return mills(x,32)
def down(x):return mills(x,33)
def pilot():
 D=np.array([[k,k*.00064,e*1e-36] for k,e in E.items()])
 # Common stopping clock. Tail parameter chosen by static moment bound.
 x=np.arange(27,301)/100
 risk=D[None,:,2]/np.maximum(x[:,None]-D[None,:,1],1e-80)
 best=np.argmin(risk,axis=1)
 r=risk[np.arange(len(x)),best]
 z=np.floor(-ndtri(r)*1000-2)/1000
 v=np.sqrt(2*x)
 knots=np.arange(40,321)/20
 t=knots[:,None]/(2*v)
 price=ndtr(v-t)-np.exp(knots[:,None])*ndtr(-v-t)+ndtr(v-z)+r*np.exp(knots[:,None]/2-x)
 k=price.argmin(axis=1)
 return np.c_[knots,x[k],D[best[k],0],z[k],price.min(1)]
def check(row):
 s,l,idx,z,_=row
 s,l,z=(R(round(float(u)*1000))/1000 for u in (s,l,z))
 idx=int(idx)
 r=R(E[idx])/10**36/(l-R('.00064')*idx)
 v=iv.sqrt(2*l)
 assert z>v and r>0 and down(z)>r
 a=s/(2*v)
 assert a>v
 t=iv.exp(s/2-l)
 upper=up(a-v)-iv.exp(s)*down(a+v)+up(z-v)+t*r
 assert upper>0
 return s,upper
def pay(hinges,delta,i):
 t,u=hinges[i]
 a=iv.exp(-t/2)
 C=t*(1+a)/(1-a)
 cost=C*R(delta)
 kink=1-a*a+t*a*a-C*a*(1-a)
 assert kink>0 and 1+a*a>C*a/2
 cost+=kink*u
 def primitive(z):return z-iv.exp(-z)+C*iv.exp(-z/2)
 for (x,p),(y,_) in zip(hinges[i:-1],hinges[i+1:]):
  cost+=p*(primitive(y)-primitive(x))
 s,H=hinges[-1]
 cost+=H*(primitive(R('161.5'))-primitive(s))+R('1e-8')
 return cost
def affinity():
 # The shift changes only the invisible constant mode. Keep the sign label.
 L=R('3.34')
 a=1/(1-iv.exp(-L))
 d=R('.052433')/2+R('.000001176')+64*(R('.000015206')+R('322e-9'))
 disc=a*d
 cont=1-iv.exp(-R('.013360853'))
 print('affinity deficit, fixed sign',disc,cont)
 assert disc<R('.02822') and cont<R('.01328')
 return disc,cont
def tail():
 p0=iv.exp(14)*iv.sqrt(2*R('4.259e-51'))
 e=R('24.4')*p0+R('1e-9')
 z=49/iv.sqrt(28)
 b=R('1.5')*(e+iv.sqrt(2*p0*e)+iv.sqrt(28)*iv.exp(-z*z/2)/(iv.sqrt(2*iv.pi)*(1+z*z)))+3*e+iv.exp(-50)/2
 print('excess beyond 161.5',b)
 assert b<R('1e-8')
def main():
 data=pilot()
 seq=[check(row) for row in data]
 assert len(seq)==281
 for j,(s,h) in enumerate(seq):
  assert float(s.a)<=2+j/20<=float(s.b)+1e-13
  if j%20==0:print('s, clock, index, z, H',data[j,:4],float(h.b))
 tail()
 affinity()
 for d,i,claim in [('.02822',44,'.170'),('.01328',56,'.087')]:
  u=pay(seq,d,i)
  print('charge',d,'kink location',seq[i][0],u)
  assert u<R(claim)
if __name__=='__main__':main()
