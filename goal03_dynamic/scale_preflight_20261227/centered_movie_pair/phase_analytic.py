"""Translation-orbit conditional quadrature for sign-mixed OU development likelihood."""
from analytic_log_control import *
def run_phase(seed,outer=24,pairs=4,dt=.001,m=4):
 rng=np.random.default_rng(seed);n=round(.016/dt);A,Pc=camera_operator(dt)
 phases=np.array([np.exp(2j*np.pi*(keys[:,0]*i+keys[:,1]*j)/m)for i in range(m)for j in range(m)])
 sub=[i*m+j for i in range(m)for j in range(m)if not i%2 and not j%2]
 vals=[];start=time.time();C=covariances(dt)
 for i in range(0,outer,2):
  B=min(2,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
  sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
  pred=exact_signed(M,dt,C)
  rows=[]
  for j in range(pairs):
   hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
   p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
   Ps=[];Qs=[];Es=[];Fs=[]
   for k in range(0,len(phases),4):
    ph=phases[k:k+4];V=(M[:,None,:,:]*ph[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
    W=(M[::-1,None,:,:]*ph[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
    P1,Q1=np.split(evalpath(np.concatenate([V,W],axis=1),dt),2)
    Ps.extend(P1.reshape(len(ph),B,3));Qs.extend(Q1.reshape(len(ph),B,3))
    L1,L2=np.split(evaluate_logs(np.concatenate([V,W],axis=1),dt),2)
    Es.extend(L1.reshape(len(ph),B,2));Fs.extend(L2.reshape(len(ph),B,2))
   P1=np.array(Ps);Q1=np.array(Qs);diff=(P1-Q1)/2;mix=(P1+Q1)/2
   # centered score removes normalization derivative constant approximately; keep exact raw too.
   ctrl=(np.array(Es)-np.array(Fs))/2-pred[None,:,:2]
   base=diff.copy()
   base[...,0]-=ctrl[...,0]
   base[...,1]-=ctrl[...,1]+pred[None,:,2]*ctrl[...,0]-2.2*ctrl[...,0]
   stats=np.stack([diff[0],diff[sub].mean(axis=0),diff.mean(axis=0),base[sub].mean(axis=0),base.mean(axis=0),mix.mean(axis=0)],axis=1)
   rows.append(stats)
  vals.append(np.stack(rows,axis=1))
  print('phase',seed,i+B,time.time()-start,flush=True)
 V=np.concatenate(vals,axis=0)
 out=dict(scope='original nonlinear finite numerical development density nu3 initial; translation-invariant conditional quadrature under OU source, no physical KL',seed=seed,outer=outer,pairs=pairs,dt=dt,m=m,policies=['common_hidden','2x2_orbit','4x4_orbit','2x2+analytic_log','4x4+analytic_log'],results={str(i):summary(V[:,:,i])for i in range(5)},normalizer=float(V[:,:,5,0].mean()),elapsed=time.time()-start)
 np.savez_compressed(here/f'phase_analytic_{seed}.npz',values=V)
 print(json.dumps(out),flush=True);return out
if __name__=='__main__':
 r=[]
 for seed,dt in [(202612270458,.001),(202612270459,.0005)]:
  r.append(run_phase(seed,8,4,dt));(here/'phase_analytic.json').write_text(json.dumps(r,indent=2)+'\n')
