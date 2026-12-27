"""Targeted canonical witness backward PDE residual C∇u_C on actual past slots.
Gaussian L2 diagnostic before outward moment/integration certificate."""
from fixed_witness_canonical import CanonicalDuhamel,RefChain
from fixed_witness_wick_resolvent import raw_poly,eval_raw
from fixed_witness_ou_second_operator import multxpoly,f1,rate
from quartic_mixed_physical_response import Cpass
from physical_quartic_batch_tangent import *
from collections import defaultdict
from functools import lru_cache
def build_mons(W):
    D0=defaultdict(float)
    for ix,pairs,patterns in W.noise_terms:
        for t,w,fc,const in patterns:
            def add(k,s,v):
                a=tuple(sorted(zip(s,k)));D0[a]+=v
            add(ix,t,w)
            for cv,(i,j,k,l)in zip(fc,pairs):add([ix[k],ix[l]],[t[k],t[l]],-w*cv)
            D0[()]+=w*const
    return {p:v for p,v in D0.items()if abs(v)>1e-26}
def forward_1(future,t):
    # future tuples (time tick,mode), conditional propagation at actual time t
    P=[{():1.},{}];prev=.004*max(s for s,k in future)
    def prop(dt):
        nonlocal P
        if dt<1e-16:return
        out=[defaultdict(float),defaultdict(float)]
        for l,p in enumerate(P):
            for w,v in p.items():
                a=rate(w);out[l][w]+=v*np.exp(-a*dt)
                if l==0:
                    for u,c in Cpass(w,len(w)+2):out[1][u]+=v*c*f1(a,rate(u),dt)
        P=out
    for ts in sorted(set(s for s,k in future),reverse=True):
        prop(prev-ts*.004);prev=ts*.004
        for s,k in future:
            if s!=ts:continue
            out=[]
            for p in P:
                x=defaultdict(float)
                for w,v in p.items():
                    for u,c in multxpoly(w,k):x[u]+=c*v
                out.append(x)
            P=out
    prop(prev-t)
    return raw_poly(P[1])
def run34(seed=202612270669,n=128):
    start=time.time();W=CanonicalDuhamel(RefChain(.001));mons=build_mons(W);rng=np.random.default_rng(seed);m=1.5;qg=K+m
    ts=np.array(sorted(set([.004*j for j in range(5)]+[.001+.002*j for j in range(8)])));X=realnoise(rng,n,N)/np.sqrt(qg);film={round(float(ts[0]),12):X.copy()}
    for t0,t1 in zip(ts,ts[1:]):
        dt=t1-t0;a=np.exp(-qg*dt);sig=np.sqrt(-np.expm1(-2*qg*dt)/qg);X=a*X+sig*realnoise(rng,n,N);film[round(float(t1),12)]=X.copy()
    rows=[]
    for t in [.001+.002*j for j in range(8)]:
        X=film[round(t,12)];C0=D(X);tot=np.zeros(n);passed=0
        # aggregate same past polynomial before evaluation: all signs preserved.
        G=defaultdict(lambda:defaultdict(float))
        for word,w in mons.items():
            past=tuple((s,k)for s,k in word if s*.004<t);future=tuple((s,k)for s,k in word if s*.004>t)
            if not future:continue
            for u,c in forward_1(future,t).items():G[past][u]+=w*c
        passed=sum(len(p)for p in G.values())
        # all individual past monomials may be complex; derivative must retain phase until product.
        # Re-evaluate complex directional derivative directly.
        tot[:]=0
        for past,p in G.items():
            g=np.ones(n,complex)
            for s,k in past:g*=film[round(s*.004,12)][:,k]
            dr=np.zeros(n,complex)
            for r in range(1,8):
                ww=[w for w in p if len(w)==r and p[w]]
                for j in range(0,len(ww),256):
                    w=ww[j:j+256];ix=np.array(w,int);x=X[:,ix];cv=C0[:,ix];z=sum(cv[:,:,k]*np.prod(x[:,:,[l for l in range(r)if l!=k]],axis=-1)for k in range(r));dr+=z@np.array([p[u]for u in w])
            tot+=(dr*g).real
        rows.append(dict(t=float(t),past_patterns=len(G),raw_words=passed,RMS=float(np.sqrt(np.mean(tot*tot))),mean=float(tot.mean())))
        print(rows[-1],'elapsed',time.time()-start,flush=True)
    a=np.array([r['RMS']for r in rows]);fees=np.array([2.512]*2+[12.488]*6);out=dict(scope='Gaussian residual moment midpoint diagnostic only; physical transfer strict but quadrature/population unpriced',seed=seed,n=n,rows=rows,unweighted_midpoint_norm_integral=float(.002*np.sum(a)),provisional_transfer_weighted=float(.002*np.dot(a,fees)),elapsed=time.time()-start)
    (here/'canonical_passive_backward_residual_screen.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run34()
