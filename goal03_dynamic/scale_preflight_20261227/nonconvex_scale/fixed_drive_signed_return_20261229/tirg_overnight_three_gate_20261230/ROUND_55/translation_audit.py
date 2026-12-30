"""Read-only post-hoc original static receipts. No trajectories generated.
Translation invariance: nonzero Fourier ensemble means vanish even before stationarity.
Four initial q labels differ; cross-chain q estimator is stationary-mean unbiased only with common means.
"""
import numpy as np, json, hashlib, sys
from pathlib import Path
B=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
rows=[]
def gfit(P,K,R,ns):
    ks=np.unique(K[K!=0])[:ns]
    x=ks/R**2
    y=np.array([1/P[K==k].mean() for k in ks])
    a,b=np.linalg.lstsq(np.stack([np.ones(ns),x],axis=1),y,rcond=None)[0]
    aa,bb,cc=np.linalg.lstsq(np.stack([np.ones(ns),np.sqrt(x),x],axis=1),y,rcond=None)[0]
    return dict(intercept=float(a),slope=float(b),rmse=float(np.sqrt(np.mean((y-a-b*x)**2))),
                cusp_intercept=float(aa),cusp_slope=float(bb),cusp_quadratic=float(cc),
                direct_bare_residuals=(y-x).tolist())
def halves(d,rate,j,R):
    K=d['K'][d['low_indices']]
    q=d['physical_scalar'][::4,rate,j,:,0]
    low=d['low_modes'][:,rate,j]
    assert len(q)==len(low)
    out=[]
    for idx in np.array_split(np.arange(len(q)),2):
        a=q[idx];z=(a-a.mean())/a.std();m=a.mean(0)
        P=R**2*np.mean(abs(low[idx])**2,axis=(0,1))
        cross=R**3*(a.var()+np.var(m,ddof=1)/4)
        out.append(dict(mean=float(a.mean()),chi_pool=float(R**3*a.var()),chi_cross=float(cross),
            skew=float(np.mean(z**3)),centered_Binder=float(1-np.mean(z**4)/3),
            fit3=gfit(P,K,R,3),q_inverse=float(1/cross),
            per_chain_means=m.tolist()))
    return out
def row_subset(m,s,idx,R,K,zero):
    m=m[idx];s=s[idx];n=len(idx)
    chi=R**2*(s[:,zero].mean()-m[:,zero].real.mean()**2)
    cross=chi+R**2*np.var(m[:,zero].real,ddof=1)/n
    p=R**2*s.mean(0)
    return dict(chi_pool=float(chi),chi_cross=float(cross),Gamma0_cross=float(1/cross),
      first_shell_mass=float(1/p[K==9].mean()-9/R**2),
      fits={str(ns):gfit(p,K,R,ns) for ns in (3,5,6)})
for R,path in [(4,'first_gate_R4_static_preflight_raw_20261230'),(5,'first_gate_R5_matched_raw_20261230')]:
 p=B/path/'STATIC_DEVELOPMENT.npz'
 d=np.load(p);N=int(d['stat_count']);K=d['K'];zero=np.flatnonzero(K==0)[0];ks=np.unique(K)
 for rate,rate_name in enumerate(('coarse','fine')):
  for j,tau in enumerate(d['taus']):
   m=d['full_sum'][rate,j]/N
   s=d['full_square_sum'][rate,j]/N
   # 4 independently initialized chains, not 8 independent step sizes.
   P_raw=R**2*s.mean(0)
   P_cent=R**2*(s.mean(0)-abs(m.mean(0))**2)
   P_within=R**2*(s-abs(m)**2).mean(0)
   vs=R**2*np.var(m[:,zero].real,ddof=1)/4
   chi_pool=P_cent[zero]
   chi_cross=chi_pool+vs
   chi_within=P_within[zero]
   # q point estimates and shell widths. Raw is translation-legal ensemble estimator,
   # q pooled is biased downward if common stationary mean; cross-chain removes that bias.
   def sm(P,chi):
    x=float(P[K==9].mean()/chi)
    return {'P1':float(P[K==9].mean()),'P1_over_chi':x,'xi_over_L_2pt':float(np.sqrt(max(0.,1/x-1))/(2*np.pi))}
   rows.append(dict(R=R,rate=rate_name,tau=float(tau),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
      chi_pool=float(chi_pool),chi_cross=float(chi_cross),chi_within=float(chi_within),q_between_correction=float(vs),
      halves=halves(d,rate,j,R),fits={str(ns):gfit(P_raw,K,R,ns) for ns in (3,5,6)}, leave_one=[row_subset(m,s,np.delete(np.arange(4),ii),R,K,zero) for ii in range(4)], centered=sm(P_cent,chi_pool),raw_pool=sm(P_raw,chi_pool),raw_cross=sm(P_raw,chi_cross),
      raw_within=sm(P_raw,chi_within),nonzero_shells=[dict(k2=int(k//9),n=int((K==k).sum()),
       power_raw=float(P_raw[K==k].mean()),power_centered=float(P_cent[K==k].mean()),
       fraction_removed=float(1-P_cent[K==k].mean()/P_raw[K==k].mean()),
       fraction_removed_within=float(1-P_within[K==k].mean()/P_raw[K==k].mean())) for k in ks if k!=0]))
print(json.dumps({'scope':'finite-burn original static records only. R^2 converts raw mode squared to V times physical X squared; xi/L is dimensionless first-shell two-point diagnostic, not a true length. No new acquisition. Cross-chain q moments only population-unbiased if common stationary means, not assumed. Coarse/fine and tau paired; chains not extra independent across them.', 'rows':rows},indent=2))
