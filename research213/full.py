from pathlib import Path
src=Path(__file__).with_name('variance.py').read_text()
exec(src.split(' assert min((all-col)')[0]+'''
 f=n//8
 scores=np.exp(m-m.max(0)[None,:])[:,:,None]*v
 # propagate weighted score and partition vector over column subsets
 dp={0:np.array([[1.]])}
 for i in range(8):
  nxt={}
  for S,D in dp.items():
   for j in range(8):
    if S>>j&1:continue
    out=S|(1<<j)
    Z=D[None,:,:]*scores[i,j,:,None,None]
    if out not in nxt:nxt[out]=np.zeros((f,i+2,D.shape[1]))
    nxt[out][:,:i+1]+=Z
    nxt[out][:,i+1]+=Z[:,0]*x[i,j,:,None]
  dp={S:arr.transpose(1,0,2).reshape(i+2,-1) for S,arr in nxt.items()}
 Z=dp[255][0]
 post=dp[255][1:]/Z
 prob=Z/Z.sum()
 assert abs(post@prob-b).max()<1e-13
 rev=2*((post-b[:,None])**2@prob)
 other=[]
 for i in range(8):
  zz=prob.reshape((f,)*8).sum(axis=7-i)
  yy=((post[i]-b[i])*prob).reshape((f,)*8).sum(axis=7-i)
  other.append(2*(yy**2/zz).sum())
 other=np.array(other)
 assert min((rev-other).min(),(rev-row).min(),(all-rev).min())>-1e-15
 print(n,both,*map(np.mean,[first,row,other,rev,all-rev,rev-other-row]))
 np.savetxt(home/f'full{n}_{both}.txt',np.stack([first,row,other,rev,all-rev,rev-other-row]).T)
''')
if __name__=='__main__':
 import sys
 for n in map(int,sys.argv[1:]):
  for b in (0,1):calc(n,b)
