"""Two independent Gaussian conditional blocks at one static center."""
from longrun import *
from fractions import Fraction as F
MCORE=2**22
BMAIN=65536
seed_main=19622370673807317746783868
nc=MCORE//BMAIN
Cexact=(F('.0075'),F('.0025'))
Ltest=9
rho=F('.98')
lamb=np.array([float(rho/c) for c in Cexact])
scale=2**46
def exact_sums(logs):
 # See arithmetic.md. The accumulated integer may exceed signed int64.
 assert logs.dtype==np.int64 and logs.shape==(BMAIN,2)
 lim=11*scale
 assert -lim<=logs.min()<=logs.max()<=lim and 1024*lim<2**63
 scores=logs.reshape(-1,1024,2).sum(1,dtype=np.int64)
 return np.array([str(sum(map(int,row))) for row in scores.T])
def initmain():
 global temp,fn,tmp0,passive
 temp,fn=prepare(simd=True)
 tmp0,passive=force.prepare()
def auxblocks(X,rng):
 ux,_,_,G,*_=passive(X,X)
 g=(X*((1-a)/h)-G)*np.sqrt(.0005)
 m=np.sqrt(norm(g))
 assert np.all(m>1e-14)
 n=g/m[:,None]
 l=.5*m*(m+np.sqrt(4+m*m))
 for _ in range(2):
  z=aux(rng,len(X))
  p=scalar(z,n)
  zz=z+((np.sqrt(1+l)-1)*p)[:,None]*n
  y=X*a+np.sqrt(.002)*zz
  ratio=np.sqrt(1+l)*np.exp(.5*(m*m/l-l*(p-1)**2))
  values,meta=fn(X,y)
  w,dm,ell=meta[:,:3].T
  direct=np.sqrt(1+l)*np.exp(scalar(zz,g)-.5*m*m-.5*l*p*p)
  assert np.max(abs(dm*np.sqrt(.0005)-m))<1e-10
  assert np.max(abs(w-np.exp(norm(X)*.5-ux)))<1e-9
  assert np.max(abs(direct-ratio))<1e-10
  yield values,ratio,w/den,np.abs(ell)<1e-8
def statistic(rng,n):
 X=aux(rng,n)/np.sqrt(q)
 (v,r,w,u),(v1,r1,w1,u1)=auxblocks(X,rng)
 assert np.array_equal(w,w1)
 price=(w*r*r1)[:,None]*np.mean(v*v1,axis=2)
 err=1e-12+np.abs(price)*1e-7
 c=np.minimum(price+err,caps)
 ambiguous=u|u1
 c[ambiguous,:]=caps
 log=np.log1p(-c*lamb)
 # Downward guard for floating evaluation of the product test.
 assert np.isfinite(log).all() and np.max(abs(log))<10
 lo=np.floor((log-1e-12)*scale).astype(np.int64)
 return price,lo,ambiguous
def one(j):
 path=ROOT/('main_%03d.npz'%j)
 if path.exists():
  with np.load(path) as data:assert data['part']==j
  return
 tic=time.time()
 rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed_main,j])))
 rows=[statistic(rng,256) for i in range(BMAIN//256)]
 value,logs,bad=[np.concatenate(z) for z in zip(*rows)]
 assert len(value)==BMAIN
 name=path.with_suffix('.tmp.npz')
 np.savez_compressed(name,part=j,sha=sha256(logs.tobytes()).hexdigest(),lo=exact_sums(logs),bad=np.sum(bad),
                     minlog=logs.min(0),maxlog=logs.max(0),
                     avg=value.mean(0),mx=value.max(0),mn=value.min(0),ms=(value*value).mean(0),hit=(value>=caps).sum(0))
 name.replace(path)
 print(j,round(time.time()-tic,3),time.strftime('%H:%M:%S'),flush=True)
def collect():
 paths=[ROOT/('main_%03d.npz'%j) for j in range(nc)]
 arrays={}
 for j,path in enumerate(paths):
  with np.load(path) as data:
   assert data['part']==j
   for k in data.files:arrays.setdefault(k,[]).append(data[k])
 np.savez_compressed(here/'main.npz',**arrays)
def bounds():
 with np.load(here/'main.npz') as data:
  assert np.array_equal(data['part'],np.arange(nc))
  print('clips, gate guards',data['hit'].sum(0),data['bad'].sum())
  print('raw pair mean, rms, maxima, minima',data['avg'].mean(0),np.sqrt(data['ms'].mean(0)),data['mx'].max(0),data['mn'].min(0))
  ret=[]
  for c,row in zip(Cexact,data['lo'].T):
   log=sum(map(int,row))
   v=(Ltest-F(log,scale))*c/(rho*MCORE)
   print('main upper',v,float(v))
   ret.append(v)
  return ret
if __name__=='__main__':
 if sys.argv[1]=='pilot':
  initmain()
  rng=np.random.default_rng(1856255)
  tic=time.time()
  value,lo,bad=statistic(rng,2048)
  print('sec',time.time()-tic,'mean, se',value.mean(0),value.std(0)/np.sqrt(len(value)),'guards',bad.sum())
  print('projected upper', (Ltest/MCORE-lo.mean(0)/scale)/lamb)
 if sys.argv[1]=='formal':
  ROOT.mkdir(exist_ok=True)
  with get_context('spawn').Pool(int(sys.argv[2]),initializer=initmain) as p:
   list(p.imap_unordered(one,range(nc)))
  collect()
  bounds()
 if sys.argv[1]=='merge':collect();bounds()
 if sys.argv[1]=='price':bounds()
