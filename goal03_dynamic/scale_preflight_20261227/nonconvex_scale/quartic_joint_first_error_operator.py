"""Joint actual-camera first stationary error fee preflight.
Reference conditional polynomial M0=u_B^gamma+b_c·grad psi0, exact time integral;
spatial orbit projected covariance metric. Floating diagnostic, not physical population cert."""
from physical_quartic_batch_tangent import *
from fixed_witness_wick_resolvent import words,integ
from collections import defaultdict,Counter
from math import factorial
from scipy.sparse import csr_matrix
def run(gauge=c,save=True):
    c=float(gauge)
    t=time.time();B=Basis();keys=np.asarray(M.keys);P=[];n=B.n
    for row,(W,T,R)in enumerate(zip(B.W,B.T,B.R)):
        ix=[M.idx[tuple(k)]for k in W];out=defaultdict(float)
        for ts,sgn in [(T,.5),(R,-.5)]:
            tt=.004*ts
            for i,ki in enumerate(ix):
                if not tt[i]:continue
                rem=[j for j in range(4)if j!=i]
                for nc in range(3):
                    for sel in combinations(rem,nc):
                        oth=[j for j in rem if j not in sel];target=tuple(keys[ki]+sum((keys[ix[j]]for j in sel),np.zeros(3,int)))
                        ext=tuple(ix[j]for j in oth);pref=sgn*factorial(2)/factorial(2-nc)*np.prod([1/q[ix[j]]for j in sel]);paired=tuple((q[ix[j]],tt[j])for j in sel);unpaired=tuple((q[ix[j]],tt[j])for j in oth);cache={}
                        for wd,m in words(2-nc,target):
                            full=wd+tuple(N-1-ix[j]for j in sel);coef=(sum(K[j]for j in full)-K[ki]-c)/2;lam=sum(q[j]for j in wd)
                            if lam not in cache:cache[lam]=integ(q[ki],tt[i],paired,unpaired,lam)
                            out[tuple(sorted(wd+ext))]+=pref*m*coef*cache[lam]
        # b_c dot grad psi0, Wick insertion at initial: same contraction formula with unit time factor.
        for i,ki in enumerate(ix):
            rem=[j for j in range(4)if j!=i]
            for nc in range(3):
                for sel in combinations(rem,nc):
                    oth=[j for j in rem if j not in sel];target=tuple(keys[ki]+sum((keys[ix[j]]for j in sel),np.zeros(3,int)));ext=tuple(ix[j]for j in oth)
                    pref=B.psicoef[row]*factorial(2)/factorial(2-nc)*np.prod([1/q[ix[j]]for j in sel])
                    for wd,m in words(2-nc,target):
                        full=wd+tuple(N-1-ix[j]for j in sel);coef=(sum(K[j]for j in full)-K[ki]-c)/2
                        out[tuple(sorted(wd+ext))]+=pref*m*coef
        P.append({w:val for w,val in out.items()if abs(val)>1e-21})
    # invariant real polynomial; conjugate coefficient equal. Gaussian covariance diagonal in words.
    transforms=[(p,s)for p in permutations(range(3))for s in product([-1,1],repeat=3)]
    rot=np.array([[M.idx[tuple(k)]for k in keys[:,p]*s]for p,s in transforms]);cache={};reps={};multip={}
    def orbit(w):
        if w in cache:return cache[w]
        o={tuple(sorted(g[list(w)]))for g in rot};a=min(o)
        for z in o:cache[z]=a
        multip[a]=len(o);return a
    for p in P:
        for w in p:
            a=orbit(w)
            if a not in reps:reps[a]=len(reps)
    A=np.zeros((len(reps),n))
    for i,p in enumerate(P):
        for w,v in p.items():A[reps[orbit(w)],i]+=v
    wgt=[]
    for w in reps:wgt.append(np.prod([1/q[k]for k in w])*__import__('math').prod(factorial(k)for k in Counter(w).values())/multip[w])
    Q=np.load(here/'quartic_camera_stationarity_metric.npz')['metric'];L=np.linalg.cholesky(Q)
    Z=np.sqrt(np.array(wgt))[:,None]*(A@L)
    la=np.linalg.eigvalsh(Z.T@Z)
    out=dict(scope='Gaussian-reference actual-camera sensitivity operator, spatial orbit projection; float metric, no true population cert',n=n,orbit_words=len(reps),raw_term_counts=sum(map(len,P)),gaussian_operator_norm=float(np.sqrt(max(0,la[-1]))),gaussian_HS_norm=float(np.linalg.norm(Z)),epsilon_fee_reference=float(.508*np.sqrt(max(0,la[-1]))),elapsed=time.time()-t)
    if save:(here/'quartic_joint_first_error_operator.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)
    return list(reps),A,rot,L
if __name__=='__main__':run()
