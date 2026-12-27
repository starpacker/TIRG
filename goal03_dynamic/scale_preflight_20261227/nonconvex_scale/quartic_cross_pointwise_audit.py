"""Independent per-witness conditional assembly versus full shared Poisson matrix.
Checks earliest retained time gap and raw Poisson conversion, not physical response."""
from quartic_cross_conditional_full import *
from physical_quartic_batch_tangent import Basis,realnoise
def run6():
    t=time.time();O=Operator();F=FullCross();B=Basis()
    rng=np.random.default_rng(202612270656);X=realnoise(rng,3,N)/np.sqrt(q)
    def raw_eval(w):return np.prod(X[:,w],axis=1)if w else np.ones(len(X))
    def w_eval(w):return sum(z*raw_eval(u)for u,z in raw_wick(w).items())
    # select rows with later earliest pair, spread all endpoint patterns
    nrows=len(B.orbits);sel=[0,37,68,69,112,235,369,426];rows=[]
    for i in sel:
        x=B.orbits[i];ks=[M.idx[tuple(k)]for k,j in x];T=[j for k,j in x];R=[max(T)-j for j in T]
        vv=np.zeros(len(X),complex);cases=0;late=0
        for ts,sgn in [(T,.5),(R,-.5)]:
            items=[(ks,ts,sgn)]
            for j,k in combinations(range(4),2):
                if ks[j]+ks[k]!=N-1:continue
                rem=[p for p in range(4)if p not in [j,k]]
                cv=np.exp(-q[ks[j]]*.004*abs(ts[j]-ts[k]))/q[ks[j]]
                items.append(([ks[a]for a in rem],[ts[a]for a in rem],-sgn*cv))
            for w,ss,c in items:
                a=sorted(zip(ss,w),reverse=True);seq=tuple(k for j,k in a);tt=[j for j,k in a]
                if min(ss)>0:late+=1
                gaps=tuple(tt[j]-tt[j+1]for j in range(len(tt)-1))+(tt[-1],)
                P=O.batch(seq,[gaps]);cases+=1
                vv+=c*sum(float(v[0])*w_eval(u)for u,v in P.items())
        # Independent raw Poisson generator reconstruction q=const-L_gamma chi.
        p=F.P[:,i].tocoo();back=np.full(len(X),F.const[i],complex)
        for j,c in zip(p.row,p.data):
            w=F.ws[j];back+=c*sum(q[k]for k in w)*raw_eval(w)
            for a,b in combinations(range(len(w)),2):
                if w[a]+w[b]==N-1:back-=2*c*raw_eval(tuple(k for j,k in enumerate(w)if j not in (a,b)))
        rows.append(dict(index=i,cases=cases,late_earliest=late,max_abs_error=float(np.max(abs(vv-back))),value_norm=float(np.linalg.norm(vv))))
    out=dict(scope='auxiliary reference pointwise conditional assembly audit, finite algebra numerical',rows=rows,max_abs_error=max(r['max_abs_error']for r in rows),late_earliest=sum(r['late_earliest']for r in rows),elapsed=time.time()-t)
    (here/'quartic_cross_pointwise_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run6()
