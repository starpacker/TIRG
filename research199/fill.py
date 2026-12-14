from wide import *
t0=time.time()
for j in range(96):
 out=here/f'extra{j:03}.npz'
 if out.exists():continue
 old=np.load(base/f'block{j:03}.npz')
 g,b=np.random.default_rng(0),np.random.default_rng(0)
 g.bit_generator.state,_,b.bit_generator.state=json.loads(old['before'].item())
 u=old['probs']
 r=b.random(4096)
 assert np.array_equal(np.flatnonzero(r<u),old['select'])
 rows=np.flatnonzero(r<8*u)
 ids=old['ids'][rows]
 fields=[]
 for pos in range(0,int(old['total']),256):
  x=draw(g,256)
  ix=ids[(ids>=pos)&(ids<pos+256)]-pos
  if len(ix):fields.append(x[ix])
 assert g.bit_generator.state==json.loads(old['after'].item())[0]
 x=np.concatenate(fields)
 vals=[]
 for pos in range(0,len(x),16):
  part=x[pos:pos+16]
  if len(part)<16:part=np.concatenate([part,np.repeat(part[:1],16-len(part),axis=0)])
  X=cp.asarray(part)
  p=np.minimum(1,cp.asnumpy(screen(X))[:,-1]+1e-8)
  count=min(16,len(x)-pos)
  assert np.max(abs(u[rows[pos:pos+count]]-p[:count]))<1e-9
  vals.append(cost(X)[:count])
 tmp=here/'pending.npz'
 np.savez_compressed(tmp,rows=rows,vals=np.concatenate(vals))
 tmp.replace(out)
 print(j,len(rows),time.time()-t0,flush=True)

