from pathlib import Path
home=Path(__file__).resolve().parent
h=home.parent/'research205'
exec((h/'split.py').read_text().split('def calculate')[0].replace('here=Path(__file__).resolve().parent','here=h'))
from math import factorial
sub=list(combinations(range(7),3))
all7=set(range(7))
sel=[tuple(sorted(all7-set(t))) for t in sub]
def matrix(groups):
 n=len(groups[0])
 out=[]
 for j in range(1,n+1):
  sets=list(combinations(range(7),j))
  M=np.array([[set(s).issubset(t) for t in groups] for s in sets],float)
  out.append(M*((-1)**(n-j)*j**n/factorial(n)))
 return np.vstack(out)
T=np.hstack([np.vstack([matrix(sub),np.zeros((35,35))]),matrix(sel)])
assert np.max(abs(T.sum(0)-1))<1e-12
def run(both,adapt):
 V=np.stack([nu(j,both) if adapt else proposal(np.ones(112)) for j in k],1)
 X=np.loadtxt(d/f'scores{both}.txt')
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 L=logsumexp(r+np.logaddexp(p,q),axis=-1)
 wt=softmax(L[k,A].sum(1))
 ref=np.loadtxt(here/f'jack{both}{adapt}.txt').reshape(8,4,9)
 out=[]
 for i in k:
  B=A[:,k!=i]
  x=X[i,A[:,i]]
  a=np.exp(L[i,B]+V[k[k!=i],B]-L[k[k!=i],B])
  y=X[i,B]
  vv=a*y
  u=np.stack([vv[:,s].sum(1)/a[:,s].sum(1) for j in range(1,5) for s in combinations(range(7),j)])
  f,g=np.split(T.T@u,2)
  b=wt@x
  r3=wt@(x-f.mean(0))
  r4=wt@(x-g.mean(0))
  assert abs(r3-ref[i,2,2]+ref[i,2,3])<1e-13
  base=2*wt@((f+g)*x-f*g).mean(0)
  for lam in [.25,.5,1,2]:
   lo=base-.5*(lam*r3-r4)**2/lam
   hi=base+.5*(lam*r3+r4)**2/lam+46*b**4+1.94e-10
   out.append([i,lam,r3,r4,base,lo,hi])
 np.savetxt(home/f'pair{both}{adapt}.txt',out)
 print(both,adapt,np.array(out).reshape(8,4,-1).mean(0)[:,4:],flush=True)
for b0 in (0,1):
 for flag in (0,1):run(b0,flag)
