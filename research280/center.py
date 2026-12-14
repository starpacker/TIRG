from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'research278'))
from bound import *
source=(root/'research278/bound.py').read_text()
exec(source[source.index('def wk'):source.index(' rem=sum')]+"""
 return cs,ls,Y,F,parts,m2
""")
def run(X):
 cs,ls,Y,F,parts,m2=wk(X,0)
 b1,b2,b3=[np.sqrt(v)*k**.25 for k,v in zip([3,15,93],m2)]
 # fourth moment of the vector by Minkowski and parity
 nl=np.sqrt((b1+b3)**4+6*(b1+b3)**2*b2**2+b2**4)*h/144
 def response(sign):
  delta=h*.02*sign*F
  y=Y+delta
  a=inv(delta)/S
  b=inv(delta*V)
  shell=y*(q==46)
  val=inv(shell)/S
  k=S*(46-12.99/.246)
  u=red(abs(y)**2-abs(X)**2)[:,5]/24+s*s
  r=[]
  for j,c,l in zip(range(2,5),cs,ls):
   v=c*a**j+l*a**(j-1)*b
   d=j*c*a**(j-1)+l*((j-1)*a**(j-2)*b+k*a**(j-1))
   d2=j*(j-1)*c*a**(j-2)+2*k*(j-1)*l*a**(j-2)
   if j>=3:d2+=l*(j-1)*(j-2)*a**(j-3)*b
   r.append(u*avg(v)+2*s*s/24*avg(val*d)+s*s/123*avg(d2))
  return np.array(r)
 e=(response(1)+response(-1))/2-response(0)
 o=(response(1)-response(-1))/2
 return np.vstack([e,o,parts,nl])
if __name__=='__main__':
 O,we,w0,wp,wm,_=np.load(root/'research279/46.npy')
 v=np.hstack([run(x) for x in np.split(X,32)])
 np.save(root/'research280/v.npy',v)
 e=v[:3].sum(0)
 z=np.linalg.norm(v[6:9],axis=0)
 nl=v[-1]
 y=(wp+wm)/2-w0-e/2
 err=we*(z/2+nl)
 for x in [e,v[0],v[1],nl,z,y,err,y-err]:
  print(np.mean(x),np.quantile(x,[.1,.5,.9]))
 print(np.sum(y>err),np.sum(y<-err))
