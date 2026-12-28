"""Frozen R3 CV pilot. No physical execution absent explicit parent authorization.
--math-selftest only arbitrary mathematical Gaussian states, no FieldStrang step.
--execute-approved requires exact protocol/source seal and separate authorization marker.
"""
import sys,argparse,hashlib,json,os,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent;BASE=HERE.parent;sys.path.insert(0,str(BASE));sys.path.insert(0,str(BASE.parent))
from poisson_cv_power import start_factor,grad_general,a,S,G,lam,ell,h,B,MASS,keys0
PROTOCOL=BASE.parent/'PREREG_R3_TYPICAL_CV_DEVELOPMENT_20261228_ZH.md'
PROTOCOL_SHA='31afcaaf135927a39aee229e0c17dd14f55aec5f03cee017df16e80215f0c004'
ROOTS=(202612271131,202612271132);ANCHORS=(9,28,46,65,84,103,121,140)
RECEIPTS=('a4e2b7d086bbd4aed8ac493e49009e73f7b3defc57c7a83c294b3176b8782bea','a8fe051b44a4b8766bc6dd4acaa65a8cc78b9275d6064ea99b01076e6da0d617')
DT=(.001,.0005);T=.016;GL_BINS=(0,.004,.015,.04,.1,.25,.6,1.2,2.)
FIELDS=('direct','partial','full','A','B','C','CminusA')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def start_value(x,t,nquad=10):
 g0=[];si=[];sq=[];rs=[]
 for j in range(6):
  z=start_factor(x[:,j],j,t,0,0,nquad)[:,0].real;g0.append(z)
  if j<4:
   si.append(start_factor(x[:,j],j,t,lam,0,nquad)[:,0].imag*np.exp(lam*lam*G[j//2]/4))
   if j>=2:sq.append(.5*z-.5*start_factor(x[:,j],j,t,2*lam,0,nquad)[:,0].real*np.exp(lam*lam*G[j//2]))
  else:rs.append(start_factor(x[:,j],j,t,0,ell,nquad)[:,0].imag)
 z=(si[0]*g0[1]+1j*g0[0]*si[1])*(sq[0]*g0[3]-g0[2]*sq[1]+2j*si[2]*si[3])
 return (z.real*rs[0]*g0[5]-z.imag*g0[4]*rs[1])/B

def psi_values(x,dt,shift=0,nt=4,nq=10):
 # Numerical psi_hat=GL approximation to continuous integral / dt. Qdt psi_hat is same GL shifted times.
 out=np.zeros(len(x));z,w=np.polynomial.legendre.leggauss(nt)
 for lo,hi in zip(GL_BINS,GL_BINS[1:]):
  for t0,w0 in zip(lo+(1+z)*(hi-lo)/2,w*(hi-lo)/2):
   out+=w0*np.concatenate([start_value(x[j:j+128],t0+shift,nq) for j in range(0,len(x),128)])
 return out/dt

def H(x,z,remaining,nq=10):
 rr=np.broadcast_to(remaining,(len(x),));return np.concatenate([grad_general(x[j:j+128],z[j:j+128],rr[j:j+128],nq)[:,0]for j in range(0,len(x),128)])
def qstep(x,noise,dt):
 # x standardized camera Fourier real+imag; noise standard orthogonal real coords.
 aa=np.repeat(a,2);sc=np.repeat(np.sqrt(2)*S,2);e=np.exp(-dt*aa)
 return e*x+np.sqrt(-np.expm1(-2*dt*aa)/aa)*noise/sc

def score_pairs(x,z,j,dt,nt=4,nq=10):
 # x path shape (paths,nstep+1,6); z camera orth real normals (paths,nstep,6)
 m=round(h/dt);ii=np.arange(len(x));j=np.asarray(j);assert j.shape==(len(x),2)
 rows=[]
 for k,start in enumerate((0,3*m)):
  x0=x[:,start];xi=x[ii,start+j[:,k]];pnext=x[ii,start+j[:,k]+1];qnext=qstep(xi,z[ii,start+j[:,k]],dt)
  direct=H(x0,x[:,start+m],0.,nq);A=start_value(x0,0.,nq);rem=h-(j[:,k]+1)*dt
  BB=m*(H(x0,pnext,rem,nq)-H(x0,qnext,rem,nq))
  p0=x[:,start+1];q0=qstep(x0,z[:,start],dt)
  allx=np.concatenate([p0,q0,x0]);pval=psi_values(allx,dt,nt=nt,nq=nq);v1,v2,v0=np.split(pval,3);qv=psi_values(x0,dt,shift=dt,nt=nt,nq=nq)
  C=v1-v2+A-v0+qv
  rows.append(np.c_[direct,A+BB,C+BB,A,BB,C,C-A])
 return np.mean(rows,axis=0)

def seed_manifest():
 rows=[]
 for ri,R in enumerate(ROOTS):
  for c in range(4):
   for jj,ind in enumerate(ANCHORS):
    for group in range(2):
     ss=np.random.SeedSequence([20261228,103500,ri,c,jj,group]);sn,sj=ss.spawn(2);jrng=np.random.default_rng(sj);J=jrng.integers(0,4,2);Jf=2*J+jrng.integers(0,2,2)
     rows.append(dict(root=R,root_index=ri,chain=c,anchor_index=jj,static_time_index=ind,group=group,entropy=ss.entropy,normal_spawn_key=list(sn.spawn_key),insertion_spawn_key=list(sj.spawn_key),J=J.tolist(),Jfine=Jf.tolist(),antithetic_signs=[1,-1]))
 return dict(scope='fixed pilot plan, no acquisition',protocol_sha=PROTOCOL_SHA,movie_frames=[0,.004,.008,.012,.016],dt=DT,cost_ceiling=512,rows=rows,old_receipts=dict(zip(map(str,ROOTS),RECEIPTS)))

def atomic_json(p,obj):
 tmp=p.with_suffix(p.suffix+'.tmp');tmp.write_text(json.dumps(obj,indent=2)+'\n');os.replace(tmp,p)

def math_selftest():
 rng=np.random.default_rng(202612280431);x0=rng.normal(0,.5,(12,6));z1=rng.normal(size=x0.shape);z2=rng.normal(size=x0.shape)
 # Antisym detector expectation; Q_h conditional value agrees with direct pair conditional factor.
 y=rng.normal(0,.5,x0.shape);err=float(np.max(abs(H(x0,y,0.)+H(y,x0,0.))))
 err2=float(np.max(abs(H(x0,x0,h)-start_value(x0,0))))
 # Q semigroup discrete normal coupling from reference rates; algebra, no actual solver.
 q1=qstep(x0,z1,.0005);q2=qstep(q1,z2,.0005);ac=np.repeat(a,2);ee=np.exp(-ac*.0005);zz=(ee*z1+z2)/np.sqrt(1+ee**2)
 err3=float(np.max(abs(q2-qstep(x0,zz,.001))))
 # P=Q artificial exact identity: use a mathematically arbitrary constant state for zero difference; residual stationarity is tested separately via Gaussian Q integration.
 plan=seed_manifest();assert len(plan['rows'])==128 and len({tuple(q['entropy'])for q in plan['rows']})==128
 assert err<1e-12 and err2<1e-12 and err3<1e-12
 return dict(scope='pure algebra on arbitrary mathematical Gaussian states, zero actual steps',T_antisym=err,A_against_conditional=err2,OU_pair_noise_identity=err3,planned_groups=len(plan['rows']),planned_paths=512)

def physical_run(out,authorize):
 # Guard before importing any actual integration code or reading raw states.
 assert authorize==PROTOCOL_SHA and sha(PROTOCOL)==PROTOCOL_SHA,'exact protocol authorization required'
 # Parent-approved execution marker is written only by root after confirmed owner approval.
 marker=HERE/'OWNER_APPROVAL.json';assert marker.is_file(),'owner approval marker absent'
 mark=json.load(open(marker));assert mark.get('protocol_sha')==PROTOCOL_SHA and mark.get('owner_approved') is True and mark.get('source_sha')==sha(Path(__file__))
 out.mkdir(exist_ok=False);plan=seed_manifest();atomic_json(out/'PLAN.json',plan)
 assert sha(HERE/'SEED_MANIFEST.json')==sha(out/'PLAN.json')
 from static_drift_moment_diagnostic import FieldStrang,PARAM,SEEDS,H as HH,realnoise
 C0,C1=(FieldStrang(3,*PARAM[3],d)for d in DT);M=C0.model
 # Immutable root receipt read, then fixed anchors only.
 old={}
 for R,expected in zip(ROOTS,RECEIPTS):
  f=BASE.parent/f'R3_static_drift_{R}_snapshots.npz';rec=BASE.parent/f'R3_static_drift_{R}_receipt.json';assert sha(f)==expected==json.load(open(rec))['sha256'];Z=np.load(f)['snapshots'];assert Z.shape==(2,150,4,M.N);old[R]=Z[1]
 def ledger(o):
  with open(out/'COST.jsonl','a')as fp:fp.write(json.dumps(o)+'\n');fp.flush();os.fsync(fp.fileno())
 for idx,job in enumerate(plan['rows']):
  Z=old[job['root']][job['static_time_index'],job['chain']];ss=np.random.SeedSequence(job['entropy']);sn,sj=ss.spawn(2);rng=np.random.default_rng(sn)
  X0=np.stack([Z.copy(),Z.copy()]);X1=X0.copy();pf=[X1.copy()];pc=[X0.copy()];nf=[];nc=[]
  ledger(dict(group_index=idx,status='started',integrations=4,anchor=job))
  t0=time.time()
  try:
   for k in range(16):
    z=[]
    for _ in range(2):
     q=realnoise(rng,1,M.N)[0];zz=np.stack([q,-q]);z.append(zz);nf.append(zz);X1=C1.step_noise(X1,zz);assert np.isfinite(X1).all();pf.append(X1.copy())
    zc=(C1.a*C1.c*z[0]+C1.c*z[1])/C0.c;nc.append(zc);X0=C0.step_noise(X0,zc);assert np.isfinite(X0).all();pc.append(X0.copy())
   f=out/f'group_{idx:03d}.npz';np.savez_compressed(f,path_coarse=np.stack(pc,axis=1),path_fine=np.stack(pf,axis=1),noise_coarse=np.stack(nc,axis=1),noise_fine=np.stack(nf,axis=1),J=np.tile(job['J'],(2,1)),Jfine=np.tile(job['Jfine'],(2,1)),model_keys=M.keys)
   ledger(dict(group_index=idx,status='complete',integrations=4,raw_sha256=sha(f),elapsed=time.time()-t0,solver_maxres=[C0.maxres,C1.maxres],solver_iterations=[C0.it,C1.it]))
  except BaseException as e:
   f=out/f'group_{idx:03d}_PARTIAL.npz';np.savez_compressed(f,path_coarse=np.stack(pc,axis=1),path_fine=np.stack(pf,axis=1),noise_coarse=np.stack(nc,axis=1) if nc else np.empty(0),noise_fine=np.stack(nf,axis=1) if nf else np.empty(0),model_keys=M.keys)
   ledger(dict(group_index=idx,status='failed_no_retry',integrations_started=4,raw_sha256=sha(f),error=repr(e),elapsed=time.time()-t0,solver_maxres=[C0.maxres,C1.maxres]));raise
 atomic_json(out/'COMPLETE.json',dict(cost=512,groups=128,scope='physical numerical pilot only not true stationary or Gate D'))

def score_existing(out):
 # No actual integration. Scores complete sealed groups only; partial failure remains explicit.
 plan=json.load(open(out/'PLAN.json'));assert plan==json.loads(json.dumps(seed_manifest()));ledger=[json.loads(s)for s in (out/'COST.jsonl').read_text().splitlines()];passed={z['group_index']:z for z in ledger if z['status']=='complete'}
 arr=[];groups=[]
 for idx,row in sorted(passed.items()):
  f=out/f'group_{idx:03d}.npz';assert sha(f)==row['raw_sha256'];z=np.load(f);kk=[tuple(k)for k in z['model_keys']];ids=[kk.index(k)for k in keys0];groups.append(idx);V=[]
  for name,jj in [('coarse','J'),('fine','Jfine')]:
   x=z['path_'+name][:,:,ids]/S;n=z['noise_'+name][:,:,ids]*np.sqrt(2);V.append((np.stack([x.real,x.imag],axis=-1).reshape(*x.shape[:2],6),np.stack([n.real,n.imag],axis=-1).reshape(*n.shape[:2],6),z[jj]))
  arr.append(V)
 if not arr:return
 scores=[]
 for lev,dt in enumerate(DT):
  X,Z,J=(np.concatenate([v[lev][k]for v in arr])for k in range(3));scores.append(score_pairs(X,Z,J,dt))
 dat=np.stack(scores,axis=1).reshape(len(groups),2,2,len(FIELDS));np.savez_compressed(out/'SCORES.npz',scores=dat,group_ids=groups,fields=FIELDS)
 rows=[]
 if len(groups)==128:
  # ordering root,chain,anchor,independent group,anti sign,delta,field
  Y=dat.reshape(2,4,8,2,2,2,len(FIELDS))
  for ri,R in enumerate(ROOTS):
   for l,dt in enumerate(DT):
    W=Y[ri,:,:,:,:,l,:].reshape(4,8,4,len(FIELDS));nominal_var=W.reshape(-1,len(FIELDS)).var(0,ddof=1);conditional=W.var(2,ddof=1).mean((0,1));anchor_mean=W.mean(2);between=anchor_mean.reshape(-1,len(FIELDS)).var(0,ddof=1);anti=W.reshape(4,8,2,2,len(FIELDS)).mean(3);anti_cond=anti.var(2,ddof=1).mean((0,1));chain_mean=anchor_mean.mean(1);dc=Y[ri,:,:,:,:,1,:]-Y[ri,:,:,:,:,0,:];dcm=dc.mean((1,2,3))
    rows.append(dict(root=R,dt=dt,fields=FIELDS,mean=W.mean((0,1,2)).tolist(),chain_SE=(chain_mean.std(0,ddof=1)/2).tolist(),conditional_variance=conditional.tolist(),between_anchor_variance=between.tolist(),nominal_variance=nominal_var.tolist(),antithetic_conditional_variance=anti_cond.tolist(),conditional_direct_over_full=float(anti_cond[0]/anti_cond[2]),conditional_direct_over_partial=float(anti_cond[0]/anti_cond[1]),raw_four_conditional_direct_over_full_secondary=float(conditional[0]/conditional[2]),raw_four_conditional_direct_over_partial_secondary=float(conditional[0]/conditional[1]),paired_fine_minus_coarse=dcm.mean(0).tolist(),paired_chain_SE=(dcm.std(0,ddof=1)/2).tolist()))
 atomic_json(out/'SCORE_SUMMARY.json',dict(scope='numerical development only; old anchor stationarity not assumed; primary conditional variance across two independent antithetic group means; raw-four secondary, correlated samples',complete_groups=len(groups),recorded_status=ledger,rows=rows,engineering_nominal_both_fine_10x=bool(len(rows)==4 and all(r['conditional_direct_over_full']>=10 for r in rows if r['dt']==.0005))))

if __name__=='__main__':
 p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--math-selftest',action='store_true');g.add_argument('--freeze-seed-manifest',action='store_true');g.add_argument('--execute-approved',type=Path);g.add_argument('--score-existing',type=Path);p.add_argument('--protocol-sha');args=p.parse_args()
 if args.math_selftest:atomic_json(HERE/'MATH_SELFTEST.json',math_selftest());print(math_selftest())
 elif args.freeze_seed_manifest:assert sha(PROTOCOL)==PROTOCOL_SHA;atomic_json(HERE/'SEED_MANIFEST.json',seed_manifest())
 elif args.execute_approved:physical_run(args.execute_approved,args.protocol_sha)
 else:score_existing(args.score_existing)
