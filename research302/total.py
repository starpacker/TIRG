from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research301/total.py').read_text().split("if __name__")[0].replace("exec(open(__file__.replace('total.py','high.py')).read())","exec((root/'research301/high.py').read_text().replace('np.save','if False:np.save'))"))
delta,hg,op=load('research302/data.npy').T
v[3]-=np.sqrt(3)*a*h
v[4]-=2*a*d
from itertools import product as pairs
modes=set(k for k in pairs(range(-3,4),repeat=3) if sum(u*u for u in k)<=9)
def term(i,j,k):
 return -9*sum(v*b for v,b in zip(i,j))*(.001*(1+9*sum(v*v for v in k))-1)
norms=[]
for i in modes:
 n=0
 for j in modes:
  k=tuple(-u-b for u,b in zip(i,j))
  if k in modes:n+=(.01*.002**1.5*(term(i,j,k)+term(j,k,i)+term(k,i,j))/3)**2
 norms.append(n)
print(max(norms))
v[4]+=a*np.sqrt(d*d+18*max(norms))
quad=np.sqrt(2*h**4+op**2*2*h*h)/2
v[4]+=quad-np.sqrt(6)*h*h/2
assert np.all(v[3:]>0)
high=np.linalg.norm(v,axis=0)

whole=np.linalg.norm(np.vstack([v[3]+np.sqrt((a*h)**2+hg**2),v[4:]]),axis=0)
one+=hg-np.sqrt(2)*a*h
full=np.linalg.norm([abs(m)+c,one,two,whole],axis=0)
local=np.linalg.norm(load('research280/v.npy')[7:9],axis=0)
gate=.5*(full+whole)*local+full*load('research282/result.npy')[:,0]
err=base+high*A+gate
q=center+delta
for item in [delta,high*A,gate,err,q]:
 print(np.mean(item**2)**.5)
print(sum(q>err),sum(q< -err),np.linalg.norm(err)/np.linalg.norm(q))
np.save(root/'research302/total.npy',[q,err])
