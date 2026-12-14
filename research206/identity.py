from pathlib import Path
here=Path(__file__).resolve().parent
h=here.parent/'research205'
exec((h/'split.py').read_text().split('def calculate')[0].replace('here=Path(__file__).resolve().parent','here=h'))
from math import comb,factorial
out=Path(__file__).resolve().parent
def projected(a,x,y,wt,m):
 f=loss=0
 ds=a-1
 for j in range(1,m+1):
  c=(-1)**(m-j)*comb(m,j)*j**m/factorial(m)
  for sub in combinations(range(a.shape[1]),j):
   p=a[:,sub]
   u=(p*y[:,sub]).sum(1)/p.sum(1)
   z=c/comb(a.shape[1],j)
   f+=z*u
   loss+=z*u*(p.mean(1)-1)**m
 prod=sum(ds[:,sub].prod(1) for sub in combinations(range(a.shape[1]),m))/comb(a.shape[1],m)
 return wt@(x-f),(-1)**m*(wt@(x*prod-loss))
def test(both):
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 L=logsumexp(r+np.logaddexp(p,q),axis=-1)-proposal(np.ones(112))[:,None]
 X=np.loadtxt(d/f'scores{both}.txt')
 rec=[]
 for e in [1,.5,.25,.125,.0625,.03125,.015625]:
  wt=softmax(e*L[k,A].sum(1))
  for i in k:
   B=A[:,k!=i]
   x=X[i,A[:,i]];y=X[i,B]
   a=np.exp(e*(L[i,B]-L[k[k!=i],B]))
   a/=((a.min()+a.max())/2)
   for m in (1,2,3):
    u,v=projected(a,x,y,wt,m)
    assert abs(u-v)<1e-13,(i,m,u,v)
    if m==3 and e==1:
     vals=np.loadtxt(here/f'jack{both}0.txt')[4*i+2]
     assert abs(vals[2]-vals[3]-u)<1e-13
    rec.append([e,i,m,u,v,abs(a-1).max()])
 np.savetxt(out/f'raw{both}.txt',rec)
 z=np.array(rec).reshape(7,8,3,6)
 print(both,2*(z[:,:,:,3]**2).mean(1),z[:,0,0,-1])
for b0 in (0,1):test(b0)
