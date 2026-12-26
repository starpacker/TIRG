import numpy as np,json
from pathlib import Path
def stat(A):
 z=A[...,0].real;S0=np.mean((z-z.mean())**2);S1=np.mean(abs(A[...,1:])**2);ratio=S0/S1;return np.array([S0,S1,ratio,np.sqrt(max(0,ratio-1))/(2*np.pi)])
def audit(stem,seed):
 J=json.load(open(stem+'.json'));d=np.load(f'active_wide_{seed}.npz');film=d['film'];M=d['mom'];u=J['u_eff'];g=J['g_eff'];rows=[]
 for i,r in enumerate(J['rs']):
  A=film[:,i];n=A.shape[1];v=stat(A);j=np.array([stat(np.delete(A,k,axis=1))for k in range(n)]);se=np.sqrt((n-1)/n*np.sum((j-j.mean(0))**2,axis=0))
  z,V,G,x3=np.moveaxis(M[:,i],-1,0);q2=V-z*z;q3=x3-z**3-3*z*q2;S=g*G-u*q3/6;B=S-r*z-u*z**3/6-u*z*q2/2
  rows.append(dict(rprime=r,moments=v.tolist(),jackknife_SE=se.tolist(),per_chain=[stat(A[:,k:k+1]).tolist()for k in range(n)],z_chain=z.mean(0).tolist(),active_source=float((g*G).mean()),skew_source=float((-u*q3/6).mean()),effective_source=float(S.mean()),balance_residual=float(B.mean()),clock=J['rows'][i]['tau_first_shell']))
 return rows
if __name__=='__main__':
 out={'scope':'development finite-burn numerical R5 scans, independent chain jackknife descriptive only, not confidence/continuum', 'lower_mass':audit('active_R5_matching',202612270595)}
 if Path('active_R5_upper_mass.json').exists():out['upper_mass']=audit('active_R5_upper_mass',202612270596)
 Path('matching_scan_audit.json').write_text(json.dumps(out,indent=2)+'\n')
 for panel in ['lower_mass','upper_mass']:
  for r in out.get(panel,[]):print(panel,r['rprime'],r['moments'][3],r['jackknife_SE'][3],r['effective_source'])
