from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
path=Path(__file__).parent
d=np.load(path/'full.npz');f=np.load(path/'gram.npz')
G,T,Y,y=[d[k] for k in ['G','T','Y','y']]
X=f['X'][:,:4]
R=G-Y.T@Y
S=T-(X-Y).T@(X-Y)
B=f['8'][:4,:4]
F=sum(f[str(i)][:4,:4] for i in (4,5,6,7,9,10))
assert eigvalsh(S).min()>0
def ratio(M):return 1/np.sqrt(y@np.linalg.solve(M,y))
for A,H in [(G,T),(R,S)]:
 h=np.sqrt(max(eigvalsh(H,A)))
 lo=(1-h)*ratio(A)
 for j in range(1,1000):
  t=j/1000
  J=(1-t)*A+(1-1/t)*H
  if min(eigvalsh(J))>0:lo=max(lo,ratio(J))
 v=np.linalg.solve(A,y)
 print('norm bracket',lo,(np.sqrt(v@A@v)+np.sqrt(v@H@v))/abs(v@y))
print('selected test with fixed simple coefficients')
for v in [np.array([1,11,1,-4]),np.array([1,0,-.6,0])]:
 print(v,'before',np.linalg.norm(X@v)/abs(v@y),'after',np.sqrt(v@(F+B)@v)/abs(v@y))
# pay all output of degree 8 by triangle, other degrees orthogonal
from scipy.optimize import minimize
def coeff(t):return np.r_[t,(1-y[:3]@t)/y[3]]
def val(t):
 v=coeff(t)
 return np.sqrt(sum(np.sqrt(v@M@v) for M in (R,S,B))**2+v@F@v)
w=np.linalg.solve(R,y)
res=minimize(lambda t:val(t*1e8),w[:3]/(w@y*1e8),method='Nelder-Mead',options={'xatol':1e-11})
v=coeff(res.x*1e8)
print('selected precondition full upper',res.fun,v/v[0],[np.sqrt(v@M@v) for M in (R,S,B,F)])
if 'L' in d:
 from precondition import canon
 cf=path/'cachecross.npz'
 if cf.exists():
  c=np.load(cf)
  _,l1,l2=np.intersect1d(c['z'],canon(f['p']),return_indices=True)
  E=X[l2].T@c['V'][l1]
  np.save(path/'xy.npy',E)
 else:E=np.load(path/'xy.npy')
 L=d['L']
 # disjoint 8 outside and inside, tail only outside
 def exact(a,detail=False):
  v=coeff(a[:3]*1e8);w=a[3:]*1e8
  r=v-w
  m=v@R@v+2*w@L@v+w@d['B']@w+2*r@E@w+r@(X.T@X)@r
  t=np.sqrt(v@S@v)
  if detail:print('v,w,8,tail,other',v*1e-8,w*1e-8,np.sqrt(m),t,np.sqrt(w@F@w))
  return np.sqrt((np.sqrt(m)+t)**2+w@F@w)
 a=np.r_[v[:3],v]*1e-8
 print('exact overlap',exact(a,True))
 r=minimize(exact,a,method='BFGS',tol=1e-9)
 print('joint correction',exact(r.x,True))
g=np.load(path/'seven.npz')
A,H=g['G'],g['T']
def lower(A,H):
 best=0
 for t in np.linspace(.001,.999,999):
  J=(1-t)*A+(1-1/t)*H
  if min(eigvalsh(J))>0:best=max(best,ratio(J))
 return best
print('7 best lower, 8+7 lower',lower(A,H),lower(G+A,T+H))
def both(a,detail=False):
 v=coeff(a[:3]*1e8);w=a[3:]*1e8
 m=exact(a)**2-w@f['7'][:4,:4]@w
 p=[np.sqrt(v@M@v) for M in (A,H)]+[np.sqrt(w@f['7'][:4,:4]@w)]
 if detail:print('7 components',p, 'other',np.sqrt(m))
 return np.sqrt(m+sum(p)**2)
opt=minimize(both,r.x,method='BFGS')
print('joint price (7 included)',both(opt.x,True))
exact(opt.x,True)
# lower bound on the upper-price formula: drop all unknown, upper-bounded and cross terms except exact retained norms
M=np.block([[R+X.T@X+A,-X.T@X+E+L.T],[-X.T@X+E.T+L,X.T@X+d['B']-E-E.T+F]])
print('price lower',1/np.sqrt(np.r_[y,np.zeros(4)]@np.linalg.solve(M,np.r_[y,np.zeros(4)])))
from scipy.linalg import block_diag
m8=M-block_diag(A,F)
def low(a):
 t,u,c=a
 return (1-t)*m8+block_diag((1-1/t)*S+(1-u)*A+(1-1/u)*(1+c)*H,(1-1/u)*(1+1/c)*f['7'][:4,:4])
def loss(a):
 if min(a)<=0 or max(a[:2])>=1:return 10.
 K=low(a)
 if eigvalsh(K).min()<=0:return 10.
 return -1/np.sqrt(np.r_[y,np.zeros(4)]@np.linalg.solve(K,np.r_[y,np.zeros(4)]))
trial=minimize(loss,[.15,.2,1.],method='Nelder-Mead')
print('true joint 7+8 norm lower after correction',trial.x,trial.fun)
