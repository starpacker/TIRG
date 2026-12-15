"""Determine the scalar envelope that follows from a hypothesized high-sector rate floor."""
from split import *
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
import fit
def curve(x,low,H,t,d,G,eta,full=True):
 V=2.09+2.514*x-.722*x*x-.08335*x**4
 A=-at(G,x).toarray()
 A[np.diag_indices(len(t))]+=r*r*x*x/4-r/2-1
 A[0,0]+=1
 B=np.einsum('i,ijk->jk',[1,x,x*x,x**3,x**4],low)
 L=[]
 for l,m in [(4,3),(3,4),(4,4)]:
  L.append(Hweights(H,l,m,x,t[d==m])[1])
 b=A[0,1:]
 def price(M):
  try:u=cho_solve(cho_factor(M[1:,1:]),b)
  except np.linalg.LinAlgError:return 1e8
  return b@u-A[0,0]
 out=[]
 for e in eta:
  D=A-B/e
  vals=[price(D)]
  if full:
   for z in (.5,1.,2.,4.):
    W=D.copy()
    W[d==3,d==3]-=(1+z)*L[0]/e
    W[d==4,d==4]-=((1+1/z)*L[1]+L[2])/e
    vals.append(price(W))
  out.append(vals)
 return np.array(out)
def analyze():
 d=np.load(here11/'curves.npz')
 x=d['x'];verts=d['U']
 # alpha + beta x + gamma x² + delta x³ - epsilon x^4
 mat=x[:,None]**np.arange(5)
 for j,e in enumerate(d['eta']):
  for tag,u in [('necessary',verts[:,j,0]),('sufficient',verts[:,j,1:].min(1))]:
   if u.max()>1e6:
    print(e,tag,'failed high matrix at',x[u.argmax()],flush=True)
    continue
   ans=minimize(fit.score,[2,2.5,-.75,0,-.08],method='SLSQP',jac=True,
    bounds=[(None,None)]*4+[(-.22,-.0001)],
    constraints=[dict(type='ineq',fun=lambda v:mat@v-u,jac=lambda v:mat)],options=dict(ftol=1e-10))
   print(e,tag,'projected scalar',ans.fun,'coef',ans.x,'contact',x[mat@ans.x-u<.001],flush=True)
def run():
 G,t,d=form(4)
 low=np.load(here11/'link.npz')
 H=dict(np.load(here11/'hist.npz'))
 A=low['5']+low['6']
 x=np.r_[np.arange(-7,-3,.5),np.arange(-3,3.51,.125),np.arange(4,7.5,.5)]
 eta=np.array([.4,.5,.6,.7,.8,.9,1.])
 out=[]
 for i,v in enumerate(x):
  M=curve(v,A,H,t,d,G,eta)
  out.append(M)
  if i%10==0:print('x',v,'joint floors',M[:,1:].min(1),flush=True)
 np.savez(here11/'curves.npz',x=x,U=out,eta=eta)
 analyze()
if __name__=='__main__':run()
