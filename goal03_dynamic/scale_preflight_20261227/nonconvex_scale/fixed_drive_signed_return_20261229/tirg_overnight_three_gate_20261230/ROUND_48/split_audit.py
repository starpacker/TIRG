"""Original archived coarse split-step reanalysis. No physical propagation, acquisitions, confirmation.
The split formula is the same documented one used by field_response_posthoc.py.
All finite-window summaries/nominal predictable bracket scales are descriptive, not stationary CI.
"""
from pathlib import Path
import argparse,json,hashlib,itertools,math
import numpy as np
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent.parent
DIRS={4:"first_gate_R4_static_preflight_raw_20261230",5:"first_gate_R5_matched_raw_20261230"}
DEGS=(1,3,5); LAGS=(1,2,4,8,16,32,64)
DRAW=np.array(list(itertools.product(range(4),repeat=4)))
def split_params(R,tau,H,K):
    r=R*R*tau;u=R/3;g=.02*(R/3)**-.5
    def b_at(m):
        v=np.sum(1/(m+K));src=g*np.sum(K/(m+K))
        return brentq(lambda b:r*b+u*(b**3+3*b*v)/6-src,0.,40.)
    m=brentq(lambda m:m-r-u*(b_at(m)**2+np.sum(1/(m+K)))/2,.001,100.)
    beta=R*R*(-np.expm1(-m*H))/m
    var=(-np.expm1(-2*m*H))/m/R
    return m,beta,var
def fit(x,y,d):
    m=float(x.mean());s=float(x.std())
    A=np.vander((x.ravel()-m)/s,d+1,increasing=True)
    c=np.linalg.lstsq(A,y.ravel(),rcond=None)[0]
    return m,s,c
def fit_score(x,d,V):
    m=float(x.mean());s=float(x.std()); A=np.vander((x.ravel()-m)/s,d+1,increasing=True)
    G=A.T@A/len(A); v=np.r_[0,A[:,:d].mean(0)*np.arange(1,d+1)/s]
    return m,s,np.linalg.solve(G+1e-12*np.eye(d+1),-v/V)
def pval(spec,x,order=0):
    m,s,c=spec
    for k in range(order):
        c=c[1:]*np.arange(1,len(c))/s
    return np.polynomial.polynomial.polyval((x-m)/s,c)
def primitive(spec,x):
    m,s,c=spec
    return np.polynomial.polynomial.polyval((x-m)/s,np.r_[0,s*c/np.arange(1,len(c)+1)])
def raw_moments(mu,var,n):
    a=[np.ones_like(mu),mu]
    for k in range(2,n+1):
        a.append(mu*a[-1]+(k-1)*var*a[-2])
    return np.asarray(a[:n+1])
def audit(arr,spec,V,tau,bet,var):
    # Left endpoint sample q,b per actual archived coarse transition; N = n_time-1.
    q=arr[:-1,0]; nxt=arr[1:,0]; A=arr[:-1,1]; b=arr[:-1,9]; N=len(q)
    dp=nxt-q; mu=bet*b; xi=(dp-mu)/np.sqrt(var); p=pval(spec,q);der=pval(spec,q,1)
    degree=len(spec[2]);Fdegree=degree # degree(p)+1
    a=np.array([pval(spec,q,k-1)/math.factorial(k) for k in range(1,Fdegree+1)])
    mm=raw_moments(mu,var,2*Fdegree)
    cond=np.sum(a*mm[1:Fdegree+1],axis=0)
    realized=np.sum(a*np.array([dp**k for k in range(1,Fdegree+1)]),axis=0)
    mart=realized-cond
    # Predictable conditional variance of primitive's Gaussian transition increment.
    cvar=np.zeros(N)
    for k in range(1,Fdegree+1):
        for l in range(1,Fdegree+1):
            cvar+=a[k-1]*a[l-1]*(mm[k+l]-mm[k]*mm[l])
    # Exact conditional Hermite decomposition in normalized Gaussian innovation.
    he=[np.ones(N),xi]
    for k in range(2,Fdegree+1):he.append(xi*he[-1]-(k-1)*he[-2])
    coeff=[]
    for k in range(1,Fdegree+1):
        c=sum(a[j-1]*math.comb(j,k)*mm[j-k] for j in range(k,Fdegree+1))*var**(k/2)
        coeff.append(c)
    hterms=[coeff[k-1]*he[k] for k in range(1,Fdegree+1)]
    hvar=[math.factorial(k)*coeff[k-1]**2 for k in range(1,Fdegree+1)]
    hres=np.max(np.abs(np.sum(hterms,axis=0)-mart))
    hvres=np.max(np.abs(np.sum(hvar,axis=0)-cvar))
    assert hres<1e-10 and hvres<1e-10
    assert cvar.min()>-1e-12
    cvar=np.maximum(cvar,0)
    # Exact high Taylor correction beyond beta*b*p + var*p'/2.
    higher=cond-bet*b*p-var*der/2
    scale=2*V/bet
    endpoint=scale*(primitive(spec,np.asarray(arr[-1,0]))-primitive(spec,np.asarray(arr[0,0])))/N
    mart_scaled=scale*mart.mean()
    bracket_sd=scale*np.sqrt(cvar.sum())/N
    linear_mart=scale*np.mean(hterms[0])
    linear_bracket=(scale/N)**2*float(np.sum(hvar[0]))
    higher_bracket=(scale/N)**2*float(np.sum(hvar[1:]))
    v0=.01 # fixed precision for the Gaussian exponential-martingale mixture
    log_e=.5*np.log(v0/(v0+linear_bracket))+linear_mart**2/(2*(v0+linear_bracket))
    # per-chain finite-window, conditional on training-other-chains; no joint combined p-value
    linear_95=np.sqrt((v0+linear_bracket)*np.log((v0+linear_bracket)/(v0*.05**2)))
    bias=2*(1-V*var/(2*bet))*der.mean()-scale*higher.mean()
    discrepancy=2*(V*np.mean(b*p)+np.mean(der))
    Lam=tau+np.mean(q*q+A)/6; B=V*np.mean(b*b); risk=V*np.mean((b-p)**2)
    Ud=2*Lam-2*B+risk; Um=2*Lam-B+V*np.mean(p*p)+2*np.mean(der)
    identity=endpoint-mart_scaled+bias
    assert abs(identity-discrepancy)<1e-8, (identity,discrepancy)
    return dict(n=N,Lambda=float(Lam),B=float(B),risk=float(risk),U_direct=float(Ud),U_moment=float(Um),
        discrepancy=float(discrepancy),endpoint=float(endpoint),mart_scaled=float(mart_scaled),
        finite_step_correction=float(bias),conditional_generator=float(scale*cond.mean()),
        algebra_remainder=float(discrepancy-identity),predictable_bracket_sd=float(bracket_sd),
        realized_mart_over_bracket=float(mart_scaled/bracket_sd),
        linear_mart=float(linear_mart),higher_mart=float(mart_scaled-linear_mart),
        linear_bracket=float(linear_bracket),higher_bracket=float(higher_bracket),
        linear_bracket_fraction=float(linear_bracket/(linear_bracket+higher_bracket)),
        linear_gaussian_eprocess_loge=float(log_e),linear_mixture_95_radius=float(linear_95),
        hermite_mart_replay_error=float(hres),hermite_variance_replay_error=float(hvres),
        nominal_prediction_cost_nats_per_step=float(bet**2*risk/(2*var*V)),
        U_direct_minus_realized_mart=float(Ud-mart_scaled),
        standard_innovation_mean=float(xi.mean()),standard_innovation_second=float(np.mean(xi*xi)),
        standard_innovation_lag1=float(np.corrcoef(xi[:-1],xi[1:])[0,1]))
def lagtest(q,b,l,bet,V,dt,spec):
    p=pval(spec,q[l:-l]); prev=q[:-2*l]; fut=q[2*l:]
    imp=q[2*l-1:-1]+bet*b[2*l-1:-1]
    r=prev-p; raw=r*(fut-p); rb=r*(imp-p)
    # All future q innovations from center to endpoint are martingale differences,
    # multiplied by a center-past measurable residual. Remove their realized sum exactly.
    cs=np.r_[0.,np.cumsum(b[:-1])]
    all_mean=q[l:-l]+bet*(cs[2*l:]-cs[l:-l])
    allrb=r*(all_mean-p)
    noise=raw-rb; sc=V/(l*dt)**2
    return dict(lag=l,physical_lag=l*dt,raw=float(sc*raw.mean()),last_step_rb=float(sc*rb.mean()),
        removed_mart=float(sc*noise.mean()),raw_per_pair_second=float(np.mean((sc*raw)**2)),
        rb_per_pair_second=float(np.mean((sc*rb)**2)),
        all_future_innovation_control=float(sc*allrb.mean()),
        all_control_per_pair_second=float(np.mean((sc*allrb)**2)),
        removed_all_future_mart=float(sc*(raw-allrb).mean()))
RESP_T=(1,2,4,8,16,24,32)
def response_control(arr,train_q,bet,var,V,dt):
    # Exact original coarse path score for infinitesimal uniform physical drift,
    # with initial distribution unchanged. No new intervention or acquired paths.
    q=arr[:,0]; b=arr[:,9]
    xi=(np.diff(q)-bet*b[:-1])/np.sqrt(var); score=bet/np.sqrt(var)*xi
    P=np.r_[0.,np.cumsum(score)]
    Q=np.r_[0.,np.cumsum(b[:-1]*P[:-1])]
    B=np.r_[0.,np.cumsum(b[:-1])]
    Sp=np.r_[0.,np.cumsum(P[:-1])]
    q0=float(train_q.mean())
    out=[]
    for T in RESP_T:
        l=int(round(T/dt))
        # n=0,...,len(q)-l-1; endpoint score P[n+l]-P[n].
        n=len(q)-l; pc=P[:n]
        total=P[l:]-pc
        raw=(q[l:]-q0)*total
        drift_product=Q[l:]-Q[:n]-pc*(B[l:]-B[:n])
        initial_baseline=b[:n]*(Sp[l:]-Sp[:n]-l*pc)
        ctrl=bet*l+bet*drift_product
        ctr0=bet*l+bet*(drift_product-initial_baseline)
        # stationary fluctuation relation comparator only, not true response.
        fluct=V*np.mean((q[:n]-q0)*(q[:n]-q[l:]))
        out.append(dict(lag=l,physical_horizon=l*dt,raw=float(raw.mean()),
                        drift_control=float(ctrl.mean()),initial_drift_baseline_control=float(ctr0.mean()),
                        raw_per_window_second=float(np.mean(raw*raw)),
                        drift_control_per_window_second=float(np.mean(ctrl*ctrl)),
                        baseline_control_per_window_second=float(np.mean(ctr0*ctr0)),
                        fluctuation_comparator=float(fluct)))
    return out
def desc(v):
    v=np.array(v);return dict(mean=float(v.mean()),min=float(v.min()),max=float(v.max()),negative_fraction=float(np.mean(v<0)))
def run(root):
    prov=[];rows=[];responses=[]
    for R,dd in DIRS.items():
        p=root/dd;r=json.loads((p/'RECEIPT.json').read_text())
        f=p/'STATIC_DEVELOPMENT.npz'; sh=hashlib.sha256(f.read_bytes()).hexdigest()
        N=R**3;H=r['step_coarse'];dt=R*R*H
        with np.load(f,allow_pickle=False) as z: x=z['physical_scalar'];K=z['K'];taus=z['taus']
        prov.append(dict(R=R,raw_sha256=sh,earlier_completed_updates=r['completed_step_updates']))
        for j,tau in enumerate(taus):
            arr=x[:,0,j];q=arr[:,:,0];b=arr[:,:,9];m,bet,var=split_params(R,tau,H,K)
            rs=[response_control(arr[:,i],q[:,np.arange(4)!=i],bet,var,N,dt) for i in range(4)]
            responses.append(dict(R=R,tau=float(tau),horizons=[dict(T=rs[0][a]['physical_horizon'],
                summary={k:desc([v[a][k] for v in rs]) for k in rs[0][a] if k not in ('lag','physical_horizon')})
                for a in range(len(RESP_T))]))
            for d in DEGS:
                for method in ('drift','score'):
                    held=[];lags=[]
                    for i in range(4):
                        tr=np.arange(4)!=i
                        spec=fit(q[:,tr],b[:,tr],d) if method=='drift' else fit_score(q[:,tr],d,N)
                        held.append(dict(chain=i,fit=dict(mean=spec[0],scale=spec[1],coeff=spec[2].tolist()),
                                         all=audit(arr[:,i],spec,N,tau,bet,var),
                                         half=[audit(v,spec,N,tau,bet,var) for v in np.array_split(arr[:,i],2)]))
                    if method=='drift':
                        for l in LAGS:
                            hs=[]
                            for i in range(4):
                                tr=np.arange(4)!=i
                                s=fit(q[l:-l,tr],(q[:-2*l,tr]+q[2*l:,tr])/2,d)
                                hs.append(lagtest(q[:,i],b[:,i],l,bet,N,dt,s))
                            lags.append(dict(lag=l,summary={k:desc([a[k] for a in hs]) for k in hs[0] if k not in ('lag','physical_lag')}))
                    keys=[k for k in held[0]['all'] if k!='n']
                    rows.append(dict(R=R,tau=float(tau),degree=d,method=method,split_m=float(m),beta=float(bet),noise_variance=float(var),
                       Vv_over_2beta=float(N*var/(2*bet)),held=held,
                       summary={k:desc([v['all'][k] for v in held]) for k in keys},lag_tests=lags))
    return dict(scope='coarse authorized original static development, exact split-step moment audit, NO new physical integration; no stationary population or confidence assertion',
                provenance=prov,rows=rows,response_controls=responses)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,default=ROOT);ap.add_argument('--out',type=Path,default=Path(__file__).with_name('RESULTS.json'));args=ap.parse_args()
    args.out.write_text(json.dumps(run(args.root),indent=2)+'\n')
