from pathlib import Path
s=(Path(__file__).resolve().parent/'run.py').read_text()
s=s.replace('records=[]',"""
def L(t,y):
 a=np.r_[0,t.cumsum()]
 r=1-d*np.array([10,19,46])
 c=2*d/(1-r*r)*r**abs(a[:,None,None]-a[48:65:4][None,:,None])
 mat=c[48:65:4]+np.eye(5)[:,:,None]*anchor['var']
 w=np.linalg.solve(mat.transpose(2,0,1),y.T[...,None])[...,0].T
 v=(c*w).sum(1)
 out=np.zeros((113,)+freq.shape,complex)
 out[(slice(None),*ix)]=v
 out[:,-1,[0,-1,-2],0]=v.conj()
 return out
records=[]""")
s=s[:s.index('  uniq=')]+"""
  a=L(t,y)
  w=x-a
  assert abs(L(t[::-1],y[::-1])-a[::-1]).max()<1e-11
  uniq=np.concatenate([w[:1],w[1:][t]])
  c=(uniq[0]+uniq[-1]+d*freq*uniq[1:-1].sum(0))/(2+d*freq*(len(uniq)-2)) if len(uniq)>1 else w[0]
  mat=[]
  for flip in [0,1]:
   for h0 in [0,1]:
    step=1-2*h0
    u=w if not flip else 2*c-w
    new=u[::step]+L(t[::step],y)
    if not flip and not h0:assert abs(new-x).max()<1e-12
    sub=calc(new,z[::step],t[::step],y)[0][0]
    mat.append(sub)
  mat=np.array(mat)
  for size in [1,2,4]:
   l,r=logsumexp(mat[:size],axis=0)
   records.append([j,size,l-r,(l-r)*np.tanh((l-r)/2),*list((mat-ref[0,0]).ravel())])
r=np.array(records)
np.savetxt(here/'shear.txt',r)
print(r[:,3].reshape(8,3).mean(0))
print(r[::3,6::2])
"""
exec(s)
