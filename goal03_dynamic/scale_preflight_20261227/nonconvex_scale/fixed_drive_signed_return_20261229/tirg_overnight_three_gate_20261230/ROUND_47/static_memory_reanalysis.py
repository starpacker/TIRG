"""Archived R4/R5 original zero-field DEVELOPMENT only.
No new simulation/integration; no confirmation data. Whole-chain crossfit,
fixed temporal lags and fixed blocks; resampling is descriptive, not a CI.
"""
from pathlib import Path
import argparse,itertools,json,hashlib
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
DIRS={4:"first_gate_R4_static_preflight_raw_20261230",5:"first_gate_R5_matched_raw_20261230"}
LAGS=(1,2,4,8,16,32,64)
DEGS=(1,3,5)
DRAW=np.array(list(itertools.product(range(4),repeat=4)))
def fit(x,y,deg):
    m=float(x.mean()); s=float(x.std())
    if not s>0: raise ValueError("zero training scale")
    cf=np.linalg.lstsq(np.vander((x.ravel()-m)/s,deg+1,increasing=True),y.ravel(),rcond=None)[0]
    return m,s,cf
def fit_score(x,deg,V):
    m=float(x.mean()); s=float(x.std())
    u=(x.ravel()-m)/s
    A=np.vander(u,deg+1,increasing=True)
    G=A.T@A/len(A)
    d=np.zeros(deg+1); d[1:]=A[:,:deg].mean(0)*np.arange(1,deg+1)/s
    # predetermined ridge purely to avoid singular empirical training moment matrices
    coef=np.linalg.solve(G+1e-12*np.eye(deg+1),-d/V)
    return m,s,coef
def primitive(spec,x):
    m,s,c=spec
    return np.polynomial.polynomial.polyval((x-m)/s,np.r_[0,s*c/np.arange(1,len(c)+1)])
def predict(spec,x):
    m,s,c=spec
    return np.polynomial.polynomial.polyval((x-m)/s,c)
def deriv(spec,x):
    m,s,c=spec
    return np.polynomial.polynomial.polyval((x-m)/s,c[1:]*np.arange(1,len(c))/s)
def describe(vals):
    v=np.asarray(vals,dtype=float)
    return dict(mean=float(v.mean()),min=float(v.min()),max=float(v.max()),negative_fraction=float(np.mean(v<0)),
                q025=float(np.quantile(v,.025)),q975=float(np.quantile(v,.975)))
def curvature(x,spec,V,tau,dt):
    q,A,b=x[:,0],x[:,1],x[:,9]
    p=predict(spec,q);d=deriv(spec,q)
    Lam=tau+np.mean(q*q+A)/6; B=V*np.mean(b*b); risk=V*np.mean((b-p)**2)
    momentrisk=B+V*np.mean(p*p)+2*np.mean(d)
    needed=2*(B-Lam)
    dur=(len(q)-1)*dt
    endpoint=2*V*(primitive(spec,q[-1])-primitive(spec,q[0]))/dur
    endpoint_mart_scale=np.sqrt(8*V*np.mean(p*p)/dur)
    # Deterministic Euler residual diagnostic, not asserted to be recorded Brownian noise.
    inc=np.diff(q)-dt*b[:-1]
    proxy=2*V/dur*np.sum(p[:-1]*inc)
    proxy_remainder=(momentrisk-risk)-(endpoint-proxy)
    inov=inc/np.sqrt(2*dt/V)
    inov_ac=float(np.corrcoef(inov[:-1],inov[1:])[0,1])
    return dict(Lambda=float(Lam),B=float(B),needed_D_if_Markov=float(needed),
                risk=float(risk),risk_stationary_identity=float(momentrisk),
                upper_curvature_defect=float(risk-needed),
                upper_curvature_defect_moment=float(momentrisk-needed),
                risk_stationary_discrepancy=float(momentrisk-risk),
                finite_window_endpoint_correction=float(endpoint),
                endpoint_corrected_stationarity_discrepancy=float(momentrisk-risk-endpoint),
                nominal_martingale_sd_of_identity=float(endpoint_mart_scale),
                euler_increment_residue_proxy=float(proxy),increment_proxy_identity_remainder=float(proxy_remainder),
                normalized_increment_residue_mean=float(inov.mean()),normalized_increment_residue_second=float(np.mean(inov**2)),
                normalized_increment_residue_lag1_correlation=inov_ac,
                marginal_fisher_lower_score_objective=float(-V*np.mean(p*p)-2*np.mean(d)),
                mean_b=float(b.mean()),q_stationary_IBP_discrepancy=float(1+V*np.mean((q-q.mean())*b)),
                q_variance=float(q.var()),chi=float(V*q.var()))
def pair_test(q,p,l,V,dt):
    y=q[l:-l]; r0=q[:-2*l]-p; r1=q[2*l:]-p
    raw=np.mean(r0*r1)
    return dict(n=len(y),raw=float(raw),scaled_V_over_s2=float(raw*V/(l*dt)**2),negative_fraction=float(np.mean(r0*r1<0)))
def block_stats(a,fn,block_n):
    return [fn(a[i:i+block_n]) for i in range(0,len(a)-block_n+1,block_n)]
def summarize_curv(rows):
    keys=("upper_curvature_defect","upper_curvature_defect_moment","risk","needed_D_if_Markov",
          "risk_stationary_discrepancy","q_stationary_IBP_discrepancy","mean_b","chi","Lambda","B","finite_window_endpoint_correction","endpoint_corrected_stationarity_discrepancy","nominal_martingale_sd_of_identity","marginal_fisher_lower_score_objective","euler_increment_residue_proxy","increment_proxy_identity_remainder","normalized_increment_residue_mean","normalized_increment_residue_second","normalized_increment_residue_lag1_correlation")
    out={k:describe([r["all"][k] for r in rows]) for k in keys}
    u=np.array([r["all"]["upper_curvature_defect"] for r in rows])
    out["resample_of_crossfit_held_chain_scores_not_CI"]=describe(u[DRAW].mean(axis=1))
    out["heldout_half_scores"]=describe([h["upper_curvature_defect"] for r in rows for h in r["halves"]])
    out["fixed_16_time_block_scores"]=describe([h["upper_curvature_defect"] for r in rows for h in r["blocks"]])
    return out
def datasets(root):
    for R,d in DIRS.items():
        folder=root/d
        receipt=json.loads((folder/"RECEIPT.json").read_text())
        f=folder/"STATIC_DEVELOPMENT.npz"
        # hash raw input, no export
        sh=hashlib.sha256(f.read_bytes()).hexdigest()
        with np.load(f,allow_pickle=False) as z:
            x=z["physical_scalar"]; taus=z["taus"]
        assert x.ndim==5 and x.shape[3]==4 and x.shape[-1]==12
        dt=R**2*float(receipt["step_coarse"])
        assert abs(dt-.048)<1e-12
        yield R,x,taus,dt,sh,receipt["completed_step_updates"]
def run(root):
    rows=[];provenance=[];coupling=[];mass_coupling=[]
    for R,x,taus,dt,sha,cost in datasets(root):
        V=R**3
        provenance.append(dict(R=R,raw_sha256=sha,shape=list(x.shape),previously_completed_updates=cost,
                               retained_physical_dt=dt))
        for rate in range(2):
            v=x[:,rate]
            e=np.diff(v[:,:,:,0],axis=0)-dt*v[:-1,:,:,9]
            rs=[float(np.corrcoef(e[:,0,i],e[:,j,i])[0,1]) for i in range(4) for j in range(1,len(taus))]
            mass_coupling.append(dict(R=R,rate=["coarse","fine"][rate],
                                      residual_correlation_min=min(rs),residual_correlation_max=max(rs)))
        for it,tau in enumerate(taus):
            v=x[:,:,it]
            residual=np.diff(v[:,:,:,0],axis=0)-dt*v[:-1,:,:,9]
            pairs=[]
            for i in range(4):
                a,b=residual[:,0,i],residual[:,1,i]
                pairs.append(dict(chain=i,coarse_fine_residue_correlation=float(np.corrcoef(a,b)[0,1]),
                                  coarse_fine_q_correlation=float(np.corrcoef(v[:,0,i,0],v[:,1,i,0])[0,1]),
                                  residual_ratio_rms=float(np.sqrt(np.mean((a-b)**2)/np.mean(a*a)))))
            coupling.append(dict(R=R,tau=float(tau),pairs=pairs))
        for rate in range(2):
            for it,tau in enumerate(taus):
                a=x[:,rate,it];q=a[:,:,0];b=a[:,:,9]
                block_n=round(16/dt)
                for deg in DEGS:
                    cr=[]; scorecr=[]; lagrows=[]
                    for i in range(4):
                        tr=np.arange(4)!=i
                        g=fit(q[:,tr],b[:,tr],deg)
                        h=a[:,i,:]
                        cr.append(dict(held_chain=i,fit=dict(mean=g[0],scale=g[1],coef=g[2].tolist()),
                                       all=curvature(h,g,V,tau,dt),
                                       halves=[curvature(v,g,V,tau,dt) for v in np.array_split(h,2)],
                                       blocks=block_stats(h,lambda v:curvature(v,g,V,tau,dt),block_n)))
                        gs=fit_score(q[:,tr],deg,V)
                        scorecr.append(dict(held_chain=i,fit=dict(mean=gs[0],scale=gs[1],coef=gs[2].tolist()),
                                            all=curvature(h,gs,V,tau,dt),
                                            halves=[curvature(v,gs,V,tau,dt) for v in np.array_split(h,2)],
                                            blocks=block_stats(h,lambda v:curvature(v,gs,V,tau,dt),block_n)))
                    for l in LAGS:
                        held=[]
                        for i in range(4):
                            tr=np.arange(4)!=i
                            # p(q)=predictor for average of the two endpoints under a reversible Markov projection.
                            fs=fit(q[l:-l,tr],(q[:-2*l,tr]+q[2*l:,tr])/2,deg)
                            y=q[:,i];pred=predict(fs,y[l:-l])
                            h=pair_test(y,pred,l,V,dt)
                            halves=[pair_test(v,predict(fs,v[l:-l]),l,V,dt) for v in np.array_split(y,2)]
                            # Alternative fixed small-lag predictor from independently trained q -> instantaneous b.
                            g0=fit(q[:,tr],b[:,tr],deg)
                            pr=y[l:-l]+l*dt*predict(g0,y[l:-l])
                            h2=pair_test(y,pr,l,V,dt)
                            held.append(dict(held_chain=i,fit=dict(mean=fs[0],scale=fs[1],coef=fs[2].tolist()),
                                             all=h,halves=halves,small_lag_g_predictor=h2))
                        vs=[v["all"]["scaled_V_over_s2"] for v in held]
                        lagrows.append(dict(lag_samples=l,physical_lag=l*dt,held=held,
                                            scaled_summary=describe(vs),
                                            half_summary=describe([u["scaled_V_over_s2"] for v in held for u in v["halves"]]),
                                            small_lag_g_summary=describe([v["small_lag_g_predictor"]["scaled_V_over_s2"] for v in held]),
                                            resample_not_CI=describe(np.array(vs)[DRAW].mean(1))))
                    rows.append(dict(R=R,tau=float(tau),rate=["coarse","fine"][rate],degree=deg,
                                     curvature=cr,curvature_summary=summarize_curv(cr),score_matching=scorecr,score_matching_summary=summarize_curv(scorecr),lag_tests=lagrows))
    return dict(scope="post-hoc original zero-field archived development; no new physical integration; no stationarity/CI/critical limit claim",
                provenance=provenance,paired_coarse_fine_diagnostic=coupling,paired_mass_diagnostic=mass_coupling,rows=rows)
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--root",type=Path,default=ROOT);ap.add_argument("--out",type=Path,default=Path(__file__).with_name("RESULTS.json"));args=ap.parse_args()
    args.out.write_text(json.dumps(run(args.root),indent=2)+"\n")
