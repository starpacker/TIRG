from pathlib import Path
import numpy as np,runpy
here=Path(__file__).resolve().parent
root=here.parent
z=runpy.run_path(str(root/'research024/transfer.py'))
phase=np.load(root/'research064/weights.npz')['phase']
def rotate(X):
 y=np.repeat(X,len(phase),0)
 for j in range(3):
  y[:,1,j,0]*=np.tile(phase[:,j],len(X))
  y[:,-1,-j,0]=y[:,1,j,0].conj()
 return y
def collect(path):
 X,Z,U,film,S=path
 data=[]
 for j in range(z['N']):
  b,_,_=z['mix_front'](X)
  y=X+z['d']*b+np.sqrt(2*z['d'])*Z[j]
  f=z['edge'](rotate(X),rotate(y));r=z['edge'](rotate(y),rotate(X))
  a=f[-1][:,0]-r[-1][:,0]+(f[0][:,0]-r[0][:,0])/(4*z['d'])
  take=U[j]<np.minimum(0,a[::16])
  data.append((np.repeat(z['zero'](X),16),np.repeat(z['zero'](y),16),f,r,np.repeat(take,16)))
  X=np.where(take[:,None,None,None],y,X)
 return data
# reuse the original polynomial conversion verbatim
src=(root/'research027/coeff.py').read_text()
src=src[src.index('    # coordinates'):src.index('if __name__')]
src=src.replace('(4*k+i)','(64*k+i)').replace('np.savez(','np.savez_compressed(')
exec('def convert(k,i,data):\n if True:\n  if True:\n   A=[];L=[];S=[];T=[];H=[];take=[]\n   for start,end,f,r,flag in data:\n'+src)
for k,path in enumerate(z['ctx']['paths']):
 data=collect(path)
 for i in range(64):
  convert(k,i,data)
  if i%16==0:
   p=np.load(here/('movie%d.npz'%(64*k+i)))
   q=np.load(root/'research027'/('movie%d.npz'%(4*k+i//16)))
   print(k,i,max(abs(p[key]-q[key]).max() for key in q if key!='take'),flush=True)
   assert np.array_equal(p['take'],q['take'])
