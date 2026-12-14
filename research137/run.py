from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research112/run.py').read_text().split('def evaluate')[0])
ticks=np.array(frames)
sig2=2*d/sn**2
def shift(a,edges,y):
 k=np.concatenate([[0],np.cumsum([int(t) for t,_ in edges])])
 tau=k[ticks]
 rho=1-d*qv
 mat=2*d/(1-rho**2)*rho**abs(k[:,None,None]-tau[None,:,None])
 cov=mat[ticks]+np.eye(5)[:,:,None]*sig2
 coef=np.linalg.solve(cov.transpose(2,0,1),(y[::-1]-y).T[...,None])[...,0].T
 inc=(mat*coef).sum(1)
 assert np.max(abs(inc[ticks]+coef*sig2-y[::-1]+y))<1e-12
 x=a+lift(inc[:1])
 return x,[(t,z+lift(inc[j+1:j+2]) if t else z) for j,(t,z) in enumerate(edges)]
def weight(a,edges,y):
 x=a;noise=[]
 for j,(t,z) in enumerate(edges):
  if t:x=z
  if j+1 in frames:noise.append(y[len(noise)]-x[0,mask])
 return passive(a,edges)-np.sum(abs(np.array(noise))**2/(2*sig2))
def involution(a,edges,y):
 x,e=shift(a,edges,y)
 return reverse(x,e)
def score(a,edges,y):
 f=density(a,edges[:64],y)[0]
 x,e=reverse(a,edges)
 b=density(x,e[:64],y[::-1])[0]
 return np.array([weight(a,edges,y),f,b])
result=[]
def evaluate(a,edges,y,idx,flip):
 r=score(a,edges,y)
 x,e=involution(a,edges,y)
 b=score(x,e,y)
 t,w=involution(x,e,y)
 assert [v for v,_ in edges]==[v for v,_ in w]
 err=max(np.max(abs(t-a)),max(np.max(abs(c-v)) for (_,c),(_,v) in zip(edges,w)))
 assert err<1e-11
 assert abs((r[1]-r[2])*(1-2*int(flip))-np.loadtxt(here.parent/'research111/table.txt')[idx,6])<1e-10
 dl=b[0]-r[0]
 z=np.logaddexp(r[1:],dl+b[1:])
 val=(z[0]-z[1])*(1-2*int(flip))
 result.append([idx,err,dl,*r[1:],*b[1:],val,val*np.tanh(val/2)])
 print(*result[-1],flush=True)
 rows.clear()
 np.savetxt(here/'table.txt',result)
source111=(here.parent/'research111/run.py').read_text()
src=source111
body=src[src.index('for batch,'):src.index('  loga,b,back')]+src[src.index('  endpoint,_=reverse'):src.index('  final,rv=')]+'''  evaluate(a,ext,read,idx,flip[i])
'''
exec(body)

