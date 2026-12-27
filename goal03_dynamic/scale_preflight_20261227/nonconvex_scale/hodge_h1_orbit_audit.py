"""Independent matrix-free Jacobi scalar replay of direct Hodge orbit coefficients."""
from quartic_joint_dual_gaussian_norm import *
from fast_hodge_score_values import Fast
from scipy.special import factorial as sf
qh=K+3.5
def read_h1():
    p=[]
    for line in (here/'hodge_h1_orbit.dat').read_text().splitlines():
        a=line.split();p.append((tuple(map(int,a[3:])),int(a[1]),float(a[2])))
    return p
def run12():
    t=time.time();p=read_h1();keys=np.asarray(M.keys);rot=np.array([[M.idx[tuple(k)]for k in keys[:,pp]*s]for pp,s in [(pp,s)for pp in permutations(range(3))for s in product([-1,1],repeat=3)]])
    rng=np.random.default_rng(202612270657);X=realnoise(rng,4,N)/np.sqrt(qh)
    exact=Fast(3.5,41.2).h1(X);act=np.zeros(len(X))
    norms={}
    for r in [1,3,5]:
        rows=[a for a in p if len(a[0])==r];ws=np.array([w for w,_,_ in rows]);co=np.array([z for _,_,z in rows]);vv=np.array([prod(1/qh[k]for k in w)*prod(factorial(a)for a in Counter(w).values())/m for w,m,_ in rows]);norms[r]=float(np.sqrt(vv@ (co*co)))
        pairs=list(combinations(range(r),2));double=[(a,b)for a,b in combinations(pairs,2)if not set(a)&set(b)]
        for start in range(0,len(ws),256):
            i=ws[start:start+256];u=co[start:start+256];z=np.zeros((len(X),len(i)),complex)
            for g in rot:
                w=g[i];A=X[:,w];B=np.prod(A,axis=-1)
                for j,k in pairs:
                    cov=(w[:,j]+w[:,k]==N-1)/qh[w[:,j]]
                    B-=cov*np.prod(A[:,:,[l for l in range(r)if l not in [j,k]]],axis=-1)
                for a,b in double:
                    j,k=a;l,m=b
                    cv=(w[:,j]+w[:,k]==N-1)*(w[:,l]+w[:,m]==N-1)/(qh[w[:,j]]*qh[w[:,l]])
                    B+=cv*np.prod(A[:,:,[h for h in range(r)if h not in a+b]],axis=-1)
                z+=B/48
            act+=(z@u).real
    out=dict(scope='direct scalar polynomial orbit expansion vs independent matrix-free Jacobi evaluation, diagnostic',n=len(p),norms=norms,exact=exact.tolist(),coeff_replay=act.tolist(),max_abs_error=float(np.max(abs(act-exact))),elapsed=time.time()-t)
    (here/'hodge_h1_orbit_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run12()
