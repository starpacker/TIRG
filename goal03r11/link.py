"""Low to fifth and sixth conditional blocks, no triangle between multiplicative channels."""
from pathlib import Path
import sys,inspect
here11=Path(__file__).resolve().parent
root=here11.parent
sys.path.insert(0,str(root/'goal03r10'))
import six
from six import *
def make():
 env=dict(vars(six))
 exec(inspect.getsource(six.build).replace('return apply,rates,a','return apply,rates,a,G,T,R,L,K,M,base'),env)
 op,t,a,G,T,R,L,K,M,base=env['build']()
 low=[p for p in base if len(p)<=4]
 b=len(low)
 assert b==782 and low==base[:b]
 raw=sparse.hstack((G[:b,b:],T[:,:b].T),format='csr')
 alt=sparse.vstack((G[b:,:b],R[:,:b]),format='csr')
 B=.5*(sparse.diags(1/M[:b])@raw@sparse.diags(M[b:])+sparse.diags(M[:b])@alt.T@sparse.diags(1/M[b:]))
 K=K[:b,b:]
 L=L[:b,b:]
 B=B-K/r
 x=2.25
 check=op(x,np.sin(np.arange(len(M)))*(np.arange(len(M))>=b))[:b]
 np.testing.assert_allclose(check,(B+x*L+x*x*K)@np.sin(np.arange(b,len(M))),rtol=0,atol=1e-10)
 parts=[z@sparse.diags(1/np.sqrt(t[b:])) for z in [B,L,K]]
 print('sizes',len(M),b,'nnz',[z.nnz for z in parts],flush=True)
 out={}
 for i,j in enumerate([slice(0,a-b),slice(a-b,None)],5):
  S=np.zeros((5,b,b))
  for u in range(3):
   for v in range(u+1):
    D=(parts[u][:,j]@parts[v][:,j].T).toarray()
    S[u+v]+=D if u==v else D+D.T
  out[str(i)]=S
 print('T ranges',t[b:a].min(),t[a:].min(),flush=True)
 np.savez_compressed(here11/'link.npz',**out)
if __name__=='__main__':make()
