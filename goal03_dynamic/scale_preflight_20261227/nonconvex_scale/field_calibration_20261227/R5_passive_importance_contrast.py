"""Frozen independent static-only importance contrast at the new R5 candidate.
Confidence statement is conditional on ideal Gaussian draws and exact importance
weights; the FFT, PRNG and weight generation are numerical implementations.
No active time movie, no early stopping, no combination with the failed old root.
"""
from passive_gibbs_rejection import *
from passive_iid_static_certificate import F,up_sqrt,lower_exp
from pathlib import Path
import hashlib, concurrent.futures, os
R=5;r=F('-1.7469919641889482');m=F('.5');u=F(5,3)
SEEDS=tuple(range(202612270900,202612270904));N=750000;BATCH=32;Q=10**12
PILO=F('3.1415926535897932384626');PIHI=F('3.1415926535897932384627')
K=(1+(2*PIHI*F('.255'))**2,1+(2*PILO*F('.305'))**2)
LOG=F('4.383');assert lower_exp(LOG)>80
a=u/24;s=6*(m-r)/u;B=s+up_sqrt(1/(2*a))
# Explicit bound on quantization and arithmetic with stored IEEE operands:
# each product and subtraction is on numbers of magnitude <100; binary64
# rounding < 2^-45 each, and nearest-grid rounding < 0.5e-12 plus <0.01e-12.
DELTA=F('2e-12')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def block(seed):
    assert seed in SEEDS
    p=here/f'R5_passive_importance_contrast_{seed}'
    out=p.with_suffix('.npz'); ck=p.with_suffix('.checkpoint.npz')
    if out.exists():return str(out)
    M=FieldModel(R,[(float(r),0.)],1);rng=np.random.default_rng(seed);rows=np.empty((N,3))
    j=0;st=time.time()
    if ck.exists():
        with np.load(ck,allow_pickle=False)as v:
            j=len(v['rows']);rows[:j]=v['rows'];rng.bit_generator.state=json.loads(str(v['rng']))
    while j<N:
        b=min(BATCH,N-j);X=realnoise(rng,b,M.N)/np.sqrt(M.K+float(m))
        w=np.exp(weight(M,X,float(r),float(m)));z=X[:,M.i0].real
        ss=np.mean(abs(X[:,M.K==9])**2,axis=1);rows[j:j+b]=np.c_[w,w*z*z,w*ss];j+=b
        assert np.all(np.isfinite(rows[j-b:j])) and np.max(rows[j-b:j,1])<=float(B)+1e-10
        assert np.max(rows[j-b:j,2])<=float(B/6)+1e-10
        if j%32768==0:
            tmp=p.with_suffix('.tmp.npz');np.savez(tmp,rows=rows[:j],rng=json.dumps(rng.bit_generator.state));os.replace(tmp,ck)
            print('importance contrast',seed,j,N,time.time()-st,flush=True)
    tmp=p.with_suffix('.tmp.npz');np.savez_compressed(tmp,rows=rows,seed=seed);os.replace(tmp,out)
    if ck.exists():ck.unlink()
    print('complete',seed,sha(out),time.time()-st,flush=True);return str(out)
def certify():
    stores=[];hashes={}
    for seed in SEEDS:
        p=here/f'R5_passive_importance_contrast_{seed}.npz'
        with np.load(p,allow_pickle=False)as v:
            assert int(v['seed'])==seed and v['rows'].shape==(N,3)
            stores.append(v['rows'])
        hashes[p.name]=sha(p)
    rows=np.concatenate(stores);n=len(rows);assert n==N*4
    assert np.all(np.isfinite(rows)) and np.min(rows)>=0 and np.max(rows[:,0])<=1+1e-12
    assert np.max(rows[:,1])<=float(B)+1e-10 and np.max(rows[:,2])<=float(B/6)+1e-10
    results=[]
    for i,k in enumerate(K):
        f=rows[:,1]-float(k)*rows[:,2]
        if i==1:f=-f
        assert np.max(abs(f))<100
        q=np.rint(f*Q).astype(np.int64)
        # Chunk exact integer sum, and Python unbounded integer sum of squares.
        S=sum(int(x.sum(dtype=np.int64))for x in np.array_split(q,(n+4095)//4096))
        SS=sum(int(x)**2 for x in q)
        mean=F(S,n*Q);var=(F(SS)-F(S*S,n))/((n-1)*Q*Q)
        assert var>=0
        sd=up_sqrt(var)+DELTA*up_sqrt(F(n,n-1))
        width=B*(1+k/6)
        radius=sd*up_sqrt(2*LOG/n)+7*width*LOG/(3*(n-1))
        lo=mean-DELTA-radius
        results.append(dict(k=str(k),width=str(width),sum_q=str(S),sum_q2=str(SS),mean=float(mean),std_upper=float(sd),radius=float(radius),lower=float(lo),lower_exact=str(lo),positive=lo>0))
    out=dict(scope='95% simultaneous one-sided empirical Bernstein for 2 fixed importance contrasts, conditional on ideal independent Gaussian and exact weight law. Stored-IEEE contrast computation enclosed; PRNG/FFT/weight generation not enclosed. New r, not a rewrite of prior paired FAIL.',R=R,r=str(r),m=str(m),n=n,seeds=SEEDS,raw_hashes=hashes,B=str(B),delta=str(DELTA),contrasts=results,xi_point=float(np.sqrt(rows[:,1].mean()/rows[:,2].mean()-1)/(2*np.pi)),mean_weight=float(rows[:,0].mean()),ESS=float(rows[:,0].sum()**2/np.sum(rows[:,0]**2)),conditional_static_equivalence_pass=all(x['positive']for x in results))
    (here/'R5_passive_importance_contrast_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--run',action='store_true');p.add_argument('--certify',action='store_true');p.add_argument('--workers',type=int,default=4);args=p.parse_args()
    if args.run:
        with concurrent.futures.ProcessPoolExecutor(args.workers)as pool:list(pool.map(block,SEEDS))
    if args.certify:certify()
