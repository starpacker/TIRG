from run import *
import sys
ref=np.loadtxt(here.parent/'research139/table.txt')
def work(i,n):
 f=np.load(here/f'path{i}.npz')
 a=f['x'];ext=list(zip(f['flags'],f['items'][:,None]));read=f['read']
 co,p,u=audit(a,ext)
 mid=round(u/.006)*.006-u
 nodes,weights=leggauss(n)
 ans=[]
 for t,l in [(0.,0.)]+list(zip(mid+.003*nodes,weights)):
  x,e=shiftall(a,ext,t)
  r,f,b=score(x,e,read)
  if ref[i,1]:f,b=b,f
  if t==0:assert abs(f-b-ref[i,6])<1e-9
  ans.append([t,l,r+123*t*sum(p),f,b])
  rows.clear()
  np.savetxt(here/f'grid{i}_{n}.txt',ans)
 print(i,n,flush=True)
for n in map(int,sys.argv[1:]):
 for i in range(8):work(i,n)
