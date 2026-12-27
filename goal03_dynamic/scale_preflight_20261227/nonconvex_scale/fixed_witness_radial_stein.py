"""Second exact static Stein correction of the large conservative radial term.
Same archived independent static Gibbs fields; no new physical movie."""
from fixed_witness_static_stein import *
def raw_to_wick(raw):
    out=defaultdict(float)
    for w,z in raw.items():
        for u,co in raw_wick(w).items():out[u]+=z*co*(-1)**((len(w)-len(u))//2)
    return out
def run(seed=202612270634,n=384):
    rng=np.random.default_rng(seed);X,p=sample(rng,n);W=Duhamel(RefChain(.001));U,CG,P=build(W);pr=raw_poly(P)
    pp=defaultdict(float,pr)
    for wd,w in W.p.items():pp[wd]+=w
    rad={w:-.5*c*c*len(w)*z for w,z in pp.items()if w}
    wk=raw_to_wick(rad);eta=raw_poly(inv(wk));C=Cvec_local(X);v,_=eval_raw(X,rad);_,f=eval_raw(X,eta,C);gamma=float(wk.get((),0.))
    R=np.load(here/f'fixed_witness_static_stein_{seed}.npz')['rows'];a=R[:,6];b=R[:,7];new=b+2*(gamma+f-v)
    out=dict(scope='second exact static Stein control of conservative radial term on prior actual passive Gibbs sample; exploratory reused data, no certificate',seed=seed,n=n,raw_radial_RMS=float(np.mean(v*v)**.5),radial_replacement_RMS=float(np.mean((gamma+f)**2)**.5),gamma_constant=gamma,old_total_mean=float(b.mean()),old_total_SE=float(sd(b)/np.sqrt(n)),new_total_mean=float(new.mean()),new_total_SE=float(sd(new)/np.sqrt(n)),raw_total_SE=float(sd(a)/np.sqrt(n)),control_mean=float(np.mean(new-b)),control_SE=float(sd(new-b)/np.sqrt(n)))
    (here/'fixed_witness_radial_stein.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
