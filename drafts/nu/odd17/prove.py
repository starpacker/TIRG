from optimize import budget
from spectral9 import *
def weights():
 a=[F(int(t),10000) for t in open('weights.txt')]
 assert len(a)==72 and min(a)>0
 return a
def prove():
 w=weights();u,v=budget()
 # desired: (1-x^2)*Q <= 1+(1+x)(1+...+x^95)/16
 Q=[F(0)]*97
 for j in range(24):
  p,q,r=w[2*j],w[2*j+1],w[48+j]
  D=p*q+(p+q)*r
  i=92-4*j
  Q[i]+=(p+r)/D
  Q[i+1]+=2*r/D
  Q[i+2]+=(q+r)/D
 R=[Q[i]-(Q[i-2] if i>=2 else 0)-F(1 if i in (0,96) else 2,16)-(i==0) for i in range(97)]
 for sign in [-1,1]:
  a,b,c=bern([s*sign**i for i,s in enumerate(R)],F(0))
  print('sign,depth,leaves,margin',sign,a,b,float(-c))
 z=sum(bounds()[0][48:])
 p=sum(a*b for a,b in zip(w,u+v))
 print('central, correction, cap',float(z),float(p),float(2*(z+p)))
 assert 2*(z+p)<F('.04036')
if __name__=='__main__':verifyfirst();prove()
