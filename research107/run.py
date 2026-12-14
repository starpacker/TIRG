from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research100/run.py').read_text().split('C=np.zeros')[0])
from parity_reference import freq
def compress(start,edges,expected):
 assert len(edges)==64
 out=[]
 for i in range(4):
  X=np.repeat(start[i:i+1],5,axis=0)
  s=np.array([0,1,-1,1,-1])
  sig=s[:,None,None,None]
  flags=np.zeros(5)
  cost=np.zeros(5)
  L=M=0
  for j,(a,t) in enumerate(edges):
   b,F,H=mix_front(X)
   mu=X+d*b
   y0=a[i:i+1]
   w=mu[1:]+sig[1:]*d*g*F[1:]
   delta=w-mu[0]
   if t[i]:
    end=next(k for k in [48,52,56,60,64] if k>j)
    n=sum(take[i] for _,take in edges[j:end])
    D=1-d*freq
    gain=mask*D**(2*(n-1))/sum(D**(2*k) for k in range(n))
   else:gain=0.
   # incoming: index 0 passive destination, 1,2 active sources
   # outgoing: 0 active source, 3,4 passive destinations
   delta[2:]=mu[0]+sig[3:]*d*g*F[0]-mu[3:]
   change=(1-gain)*delta
   change[2:]*=-1
   y=np.concatenate([y0,y0+change])
   c,G,J=mix_front(y)
   e=y-mu
   back=X-y-d*c
   A=H-J+(dot(e,e)-dot(back,back))/(4*d)
   with np.errstate(divide='ignore'):
    flag=np.minimum(A,0) if t[i] else np.log(-np.expm1(np.minimum(A,0)))
   flags+=flag
   residual=e[1:3]-sig[1:3]*d*g*F[1:3]
   cost[1:3]+=(dot(e[:1],e[:1])-dot(residual,residual))/(4*d)
   L+=.01*dot(e,F)[0]
   M+=1e-7*dot(F,F)[0]
   if t[i]:X=y
   if j+1 in (48,52,56,60,64):assert np.max(abs(mask*(X-X[0])))<1e-12
  assert np.max(abs(np.array([L,M])-expected[i]))<1e-9
  out.append(np.stack([s,flags,cost,np.full(5,L),np.full(5,M)],1))
 return out
src=(here.parent/'research102/run.py').read_text()
exec('for group,'+src.split('for group,')[1].split('   u,r,l,m,s=a.T')[0])
