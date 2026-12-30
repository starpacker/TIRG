"""Posthoc descriptive R7 identity diagnostics of the already authorized archive.
No additional integration. No inferential use, no acceptance threshold or selection.
"""
import sys,json
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]); raw=np.load(d/'STATIC_DEVELOPMENT.npz')
x=raw['physical_scalar']; taus=raw['taus']; V=int(json.loads((d/'RECEIPT.json').read_text())['size_R'])**3; a=.18*np.sqrt(3); c=a/9; beta=3*c*c
edges=np.array([-np.inf,-2,-1,-.5,0,.5,1,2,np.inf])
def summarize(arr,tau):
 q,A,G,C,D4,B,E5,R2,Z,b,f,Lf=np.moveaxis(arr,-1,0)
 mean=lambda x:float(np.mean(x))
 cov=lambda x,y:mean((x-mean(x))*(y-mean(y)))
 S=cov(q,q); W=q-mean(q); chi=V*S
 H=a*G-C/18-mean(q)*A/6
 Rstar=H+Lf-W*(A-mean(A))/6
 X=(1-c*q)*A+6*a*c*G
 YY=(1-c*q)*(A-mean(A))+6*a*c*(G-mean(G))
 Y=YY-mean(YY)
 l=tau+mean(A)/6+cov(q,q**3)/(18*S)
 Lambda=tau+mean(q*q+A)/6
 square=mean((b-Y/(12*c))**2)
 covR=cov(q,Rstar); varY=cov(Y,Y)/48; neg=beta*square
 M=covR+varY-neg
 lhs=l*S; rhs=(1+beta*Lambda)/V+M
 U=0.; eps=0.; z=W/np.sqrt(S)
 for lo,hi in zip(edges[:-1],edges[1:]):
  sel=(z>=lo)&(z<hi)
  if np.any(sel):
   U+=mean(sel)*(mean(Rstar[sel])-mean(Rstar))**2
   eps+=mean(sel)*float(np.var(X[sel]))
 return {'mean_q':mean(q),'S':S,'chi':chi,'l':float(l),'Lambda':float(Lambda),
         'balance_lhs':float(lhs),'balance_rhs':float(rhs),'stationary_identity_residual':float(lhs-rhs),
         'mean_bq':mean(b),'stationary_qb_residual':cov(q,b)+1/V,
         'cov_q_Rstar':covR,'var_Y_div_48':varY,'beta_negative_square':neg,'signed_M':M,
         'signed_M_over_S':M/S,'Ustar_coarse_bin_empirical_lower':U,
         'eps_coarse_bin_empirical_upper':eps,'sqrt_Ustar_bin_over_S':float(np.sqrt(U/S)),
         'eps_bin_over_48S':eps/(48*S),'V_Ustar_bin':V*U,'V_eps_bin':V*eps}
rows=[]
for rate in range(2):
 for mi,tau in enumerate(taus):
  arr=x[:,rate,mi]
  rows.append({'rate':['coarse','fine'][rate],'tau':float(tau),'all':summarize(arr,tau),
               'individual_chains':[summarize(arr[:,j],tau) for j in range(arr.shape[1])],
               'first_half':summarize(arr[:len(arr)//2],tau),'second_half':summarize(arr[len(arr)//2:],tau)})
(d/'R7_POSTHOC.json').write_text(json.dumps({'scope':'posthoc descriptive same archive; not independently stationary, no gate claim; coarse bin bounds are empirical only','rows':rows},indent=2))
