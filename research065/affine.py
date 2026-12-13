from run import *
def forms(p):
 t=p['take']
 n=np.arange(len(t))
 def coef(rev):
  mat=np.where((rev&t)[:,None,None],p['T'],p['S'])*((n>=48) if rev else (n<64))[:,None,None]
  shift=mat[:,1,0]+mat[:,0,1]
  return mat[:,0,0].sum(),np.r_[shift.sum(),mat[:,0,1]+t*(shift[::-1].cumsum()[::-1]-shift)]
 return zip(coef(False),coef(True))
def statevec(z,t):
 dx=z[:,1:]
 x=z[:,0,None]+(dx*t).cumsum(1)-dx*t
 return x,x+dx
if __name__=='__main__':
 for factor in (0,.25,.5,.75,1):
  rows=[]
  for i,state in enumerate(np.load(here/'states.npy')):
   p=np.load(root/'research027'/('movie%d.npz'%i))
   c,V=map(np.array,forms(p))
   scale=np.r_[.6,np.full(112,np.sqrt(.002))]
   V*=scale
   z=np.r_[state[0,0],state[:,1]-state[:,0]]/scale
   mid=-factor*V.T@np.linalg.solve(V@V.T,c)
   u,v=V/np.linalg.norm(V,axis=1)[:,None]
   dirs=np.array([u+v,u-v])
   dirs/=np.linalg.norm(dirs,axis=1)[:,None]
   coords=dirs@(z-mid)
   a=z-2*(np.array([[0,0],[1,0],[0,1],[1,1]])*coords)@dirs
   assert abs(np.linalg.norm(a-mid,axis=1)-np.linalg.norm(z-mid)).max()<1e-12
   x,y=statevec(a*scale,p['take'])
   R,P,Q=evaluate(p,x,y).T
   w=softmax(R+np.logaddexp(P,Q))
   s=np.tanh((P-Q)/2)
   K=lambda s:2*s*np.arctanh(s)
   rows.append([i,1/(w@w),s[0],w@s,w@K(s),K(w@s)])
  print(factor,np.mean(rows,0))
  np.savetxt(here/('affine%d.csv'%round(factor*100)),rows,delimiter=',')
