"""Price only the missing static triad in the mixed curvature identity."""
from propagate import B,here
from lift import model,load,edge,orb,gmres,LinearOperator,q
from dual import weights,forces
from edge import decode
import numpy as np
import math
def solve():
 ix=load(5)[0]
 _,adj,_,_,r=model()
 op=LinearOperator((len(r)-1,)*2,lambda x:-adj(np.r_[0.,x/r[1:]])[1:])
 rhs=np.zeros(len(r))
 rhs[ix[orb(B)]]=1.
 z,info=gmres(op,rhs[1:],rtol=5e-14,restart=60,maxiter=7)
 assert not info
 z=np.r_[0.,z/r[1:]]
 defect=rhs+adj(z)
 y=defect[0]
 print('triad source',y,'in-band coefficient max',abs(defect[1:]).max())
 assert abs(y-np.load(here/'b2.npz')['triad'][2])<1e-12
 d,m,_,b=weights(ix)
 x,n,_,_=edge(ix)
 pts=decode(x)
 c=forces()
 def price(l):
  return np.sqrt((n*math.comb(5+l,l)*(q[pts]*c[l-2,pts]).sum(1))@(z[len(ix):]**2))
 p53=np.sqrt((b*(d==5))@(z[:len(ix)]**2))
 p62=price(2)
 p63=price(3)
 total=np.hypot(p53+p62,p63)
 print('53,62,63',p53,p62,p63)
 print('combined upper estimate',total,'ratio',total/abs(y),'required common tail norm below',abs(y)/total)
 np.savez_compressed(here/'triad.npz',z=z,y=y,pay=[p53,p62,p63])
if __name__=='__main__':solve()
