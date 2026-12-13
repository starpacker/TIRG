import sys,json,time
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research052'))
from cost import cost,cp,host,screen,inv
np=host
def modes():
 modes=[(i,j,k) for i in range(-3,4) for j in range(-3,4) for k in range(4) if i*i+j*j+k*k<=9 and (k>0 or k==0 and (j>0 or j==0 and i>0))]
 assert len(modes)==61
 return np.array(modes)
m=modes();zero=m[m[:,2]==0]
def draw(g,n):
 z=g.standard_normal((n,123))
 x=np.zeros((n,13,13,7),complex)
 x[:,0,0,0]=z[:,0]/np.sqrt(1.55)
 x[:,m[:,0],m[:,1],m[:,2]]=(z[:,1::2]+1j*z[:,2::2])/np.sqrt(2*(1.55+9*(m*m).sum(1)))
 x[:,-zero[:,0],-zero[:,1],0]=x[:,zero[:,0],zero[:,1],0].conj()
 return x
def main():
 rng=[np.random.Generator(np.random.PCG64(521231+i)) for i in range(3)]
 g,a,b=rng
 t=time.time()
 for block in range(96):
  target=here/('block%03d.npz'%block)
  if target.exists():
   with np.load(target) as data:
    for r,state in zip(rng,json.loads(data['after'].item())):r.bit_generator.state=state
   continue
  before=json.dumps([r.bit_generator.state for r in rng])
  ids=[];probs=[];picked=[]
  total=0;need=4096
  while need>0:
   x=cp.asarray(draw(g,256))
   val=cp.mean((inv(x)**2-1.65)**2,axis=(1,2,3))/24
   take=np.flatnonzero(np.log(a.random(256))<-cp.asnumpy(val))[:need]
   ids.extend(take+total);total+=256
   if not len(take):continue
   y=x[cp.asarray(take)]
   prob=np.minimum(1.,cp.asnumpy(screen(y))[:,-1]+1e-8)
   assert np.isfinite(prob).all() and (prob>0).all()
   chosen=np.flatnonzero(b.random(len(take))<prob)
   if len(chosen):picked.append(cp.asnumpy(y[cp.asarray(chosen)]))
   probs.extend(prob)
   need-=len(take)
  probs=np.array(probs)
  check=np.random.Generator(np.random.PCG64(0))
  check.bit_generator.state=json.loads(before)[2]
  select=np.flatnonzero(check.random(4096)<probs)
  fields=np.concatenate(picked)
  assert len(fields)==len(select)
  vals=[]
  for pos in range(0,len(fields),32):
   part=fields[pos:pos+32]
   if len(part)<32:part=np.concatenate([part,np.repeat(part[:1],32-len(part),axis=0)])
   vals.append(cost(cp.asarray(part)))
  vals=np.concatenate(vals)[:len(fields)]
  avg=np.maximum.accumulate(vals,axis=1).mean(1)
  score=np.minimum(1.,avg/(probs[select]*(8/3)))
  assert np.isfinite(score).all()
  after=json.dumps([r.bit_generator.state for r in rng])
  temp=here/'pending.npz'
  np.savez_compressed(temp,before=before,after=after,ids=ids,total=total,probs=probs,select=select,vals=vals,score=score)
  temp.replace(target)
  print(block,total,len(select),score.sum(),score.max(),time.time()-t,flush=True)
if __name__=='__main__':main()
