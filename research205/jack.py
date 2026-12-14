from pathlib import Path
here=Path(__file__).resolve().parent
exec((here/'split.py').read_text().split('def calculate')[0])
def test(both,adapt):
 V=np.stack([nu(j,both) if adapt else proposal(np.ones(112)) for j in k],1)
 X=np.loadtxt(d/f'scores{both}.txt')
 r,p,q=np.stack([np.loadtxt(d/f'col{i}.txt').reshape(8,2,3)[:,:1+both] for i in k],1).transpose(3,0,1,2)
 L=logsumexp(r+np.logaddexp(p,q),axis=-1)
 wt=softmax(L[k,A].sum(1))
 sub=np.array(list(combinations(range(7),3)))
 M=np.zeros((len(sub),7))
 M[np.arange(len(sub))[:,None],sub]=1
 W=(M@M.T==0).astype(float)
 out=[]
 for i in k:
  B=A[:,k!=i]
  x=X[i,A[:,i]]
  a=np.exp(L[i,B]+V[k[k!=i],B]-L[k[k!=i],B])
  y=X[i,B]
  t1=[];t2=[];t3=[]
  for l in sub:
   v=a[:,l];u=v*y[:,l]
   b=v.sum(1);c=u.sum(1)
   t1.append(y[:,l].mean(1))
   t2.append(((c[:,None]-u)/(b[:,None]-v)).mean(1))
   t3.append(c/b)
  f1,f2,f3=map(np.array,[t1,t2,t3])
  for j,f in enumerate([f3,3*f3-2*f2,4.5*f3-4*f2+.5*f1,2*f3-f1]):
   t=f.mean(0)
   z=np.sum(f*(W@f),0)/W.sum()
   mu=wt@x
   u=wt@t
   l=2*wt@(2*x*t-z)
   gap=2*(mu-u)**2
   fourth=46*mu**4
   if j==0:
    old=np.loadtxt(here/f'rows{both}{adapt}.txt')[3*i+2]
    assert abs(old[4]-l)+abs(old[5]-gap)<1e-15
   out.append([i,j,mu,u,l,gap,fourth,l+gap+fourth,2*mu**2])
 np.savetxt(here/f'jack{both}{adapt}.txt',out)
 print(both,adapt,np.array(out).reshape(8,4,-1).mean(0)[:,4:8],flush=True)
for b in (0,1):
 for a0 in (0,1):test(b,a0)
