"""Independent fixed-drive conjugate-field static R8 PRECHECK only.
Replacement approved: 2 roots x 4 chains x 2900 paired stencils x (1+2)=69,600 updates; old abort reserve 2,400, total <=72,000.
No arrow movies, no confirmation, no auto-repeat or parameter changes.
Run from the pinned kernel layout. A partial/started marker means refuse repeat.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
from pathlib import Path
import argparse, sys, json, time, hashlib
import numpy as np
from field_strang_validation import FieldStrang, realnoise
HERE=Path(__file__).resolve().parent
R=8; R_EFF=-9.999687197681784; H_EFF=-25.38146681265667
ROOTS=(202612310813,202612310814)
N=4; H=.004; BURN=6.; SAMPLE=5.6; STRIDE=.04
STEPS=round((BURN+SAMPLE)/H); B=round(BURN/H); S=round(STRIDE/H); NS=round(SAMPLE/STRIDE)
CAP=3*STEPS*N
assert (STEPS,B,S,NS,CAP)==(2900,1500,10,140,34800)
def write_json_atomic(path,obj):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2)+'\n');os.replace(tmp,path)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def construct():
    C=FieldStrang(R,R_EFF,H_EFF,H);F=FieldStrang(R,R_EFF,H_EFF,H/2)
    assert C.N==F.N==2109
    assert C.alpha>0 and F.alpha>0
    assert np.max(np.abs(C.c**2-(F.a**2+1)*F.c**2))<1e-12
    return C,F
def run(root_index,out):
    seed=ROOTS[root_index]
    out.mkdir(parents=True,exist_ok=True)
    started=out/f'R8_{seed}_STARTED.json'; progress=out/f'R8_{seed}_PROGRESS.json'
    archive=out/f'R8_{seed}_unordered_static.npz'; receipt=out/f'R8_{seed}_RECEIPT.json'; failure=out/f'R8_{seed}_FAILURE.json'
    # Fail closed: if a root was at any point reserved, never start it again.
    if any(p.exists() for p in [started,progress,archive,receipt,failure]):
        raise RuntimeError('Refusing repeat physical root')
    C,F=construct()
    with started.open('x') as f:json.dump(dict(seed=seed,R=R,r_eff=R_EFF,H_eff=H_EFF,cap=CAP,scope='approved static only',started=time.time()),f)
    rng=np.random.default_rng(seed)
    X=C.initial(rng,N);Y=X.copy()
    # Same shuffled storage policy as prior approved static-only roots: write each state to preassigned slot.
    # No ordered actual movie is ever saved.
    prng=np.random.default_rng(seed+5000000)
    inverse=np.array([np.argsort(prng.permutation(NS)) for _ in range(N)])
    snap=np.empty((2,NS,N,C.N),complex);sampled=0;attempted=0;completed=0;start=time.time()
    try:
        for j in range(STEPS):
            assert attempted+3*N<=CAP
            z1=realnoise(rng,N,C.N);z2=realnoise(rng,N,C.N)
            zc=(F.a*F.c*z1+F.c*z2)/C.c
            attempted+=N;X=C.step_noise(X,zc);completed+=N
            attempted+=N;Y=F.step_noise(Y,z1);completed+=N
            attempted+=N;Y=F.step_noise(Y,z2);completed+=N
            if not (np.isfinite(X).all() and np.isfinite(Y).all()):raise FloatingPointError('nonfinite state')
            if j>=B and (j-B)%S==0:
                for c in range(N):snap[0,inverse[c,sampled],c,:]=X[c];snap[1,inverse[c,sampled],c,:]=Y[c]
                sampled+=1
            if (j+1)==10 or (j+1)%100==0:
                info=dict(seed=seed,stencils=j+1,attempted_updates=attempted,completed_updates=completed,cap=CAP,sampled_static_slots=sampled,elapsed_s=time.time()-start,maxres=[C.maxres,F.maxres])
                write_json_atomic(progress,info);print(json.dumps(info),flush=True)
        assert sampled==NS and attempted==completed==CAP
        assert np.isfinite(snap).all()
        tmp=archive.with_suffix('.tmp.npz');np.savez_compressed(tmp,snapshots=snap);os.replace(tmp,archive)
        final=dict(scope='independent calibrated static precheck only; finite burn and numerical step, no arrow or confirmation',seed=seed,R=R,r_eff=R_EFF,H_eff=H_EFF,tau=R_EFF/R**2,physical_F=H_EFF/R**2.5,coarse=H,fine=H/2,burn=BURN,sample=SAMPLE,stride=STRIDE,chains=N,attempted_updates=attempted,completed_updates=completed,cap=CAP,shape=list(snap.shape),maxres=[C.maxres,F.maxres],maxit=[C.it,F.it],sha256=sha(archive),elapsed_s=time.time()-start,raw_file=archive.name)
        write_json_atomic(receipt,final);print(json.dumps(final),flush=True)
    except BaseException as e:
        write_json_atomic(failure,dict(seed=seed,error=repr(e),attempted_updates=attempted,completed_updates=completed,cap=CAP,elapsed_s=time.time()-start,rule='No rerun. Do not use partial as accepted.'))
        raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');p.add_argument('--run-approved',action='store_true');p.add_argument('--root-index',type=int,choices=[0,1]);p.add_argument('--out',type=Path,default=HERE/'raw');args=p.parse_args()
    if args.check:
        C,F=construct();print(json.dumps(dict(scope='deterministic constructor only, zero physics steps',N=C.N,alpha=[C.alpha,F.alpha],cap_each=CAP,total=2*CAP,tau=R_EFF/R**2,physical_F=H_EFF/R**2.5)))
    elif args.run_approved and args.root_index is not None:run(args.root_index,args.out)
    else:p.error('No physical run without approved flag and a frozen root index')
