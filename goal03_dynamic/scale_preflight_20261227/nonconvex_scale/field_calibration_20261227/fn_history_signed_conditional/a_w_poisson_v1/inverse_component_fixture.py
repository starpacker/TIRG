"""Small prefix same old known-density rules; verify inverse error and δL magnitude.
Not an independent quadrature or physical sample, no outcome-based selection."""
from poisson_trial_nominal import *
if __name__=='__main__':
 old=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_DUAL_SHELL.json'))['roots'];wc=json.load(open(BASE/'R5_PASSIVE_CONDITIONAL_BBAR_CONTROL.json'))['roots'];rows=[]
 for held,seed in enumerate(ROOTS):
  beta=np.asarray(old[held]['beta']);w=np.asarray(next(z['w_coeff']for z in wc if z['held']==held and z['config']=='energy'and z['reg']==.0001));prepared=prep(beta,w);coef,h3,k3,quad,qa=prepared;c=coeff_matrix(beta)
  # Prefix cutoff fixed mathematical audit 32, not used for headline source norms.
  X,lw,_=proposal(M,5,seed);W=np.exp(lw-logsumexp(lw));Y=full(X);B=drift(M,X);P,A=decompose(M,X,B);dc=full(P+lam*X)
  allv=[];all0=[]
  for j in range(0,len(X),8):
   y=Y[j:j+8];v3,_=grad3(y,h3);vk,_=K5(y,coef);tr,_=grad3(y,trace5(c,var));a0=v3+u/6*(vk-10*tr)
   all0.append(a0);rr=[]
   for psi,gr,lg in trial(y,prepared):
    rr.append(np.stack([lg,dot(gr,dc[j:j+8]),np.sum(abs(gr)**2,axis=1),psi],axis=1))
   allv.append(np.asarray(rr))
  a0=np.concatenate(all0);z=np.concatenate(allv,axis=1)
  rows.append(dict(held=held,prefix32_gaussian_inverse_error_RMS=float(np.sqrt(W@((z[1,:,0]-a0)**2))),prefix32_a0_RMS=float(np.sqrt(W@(a0*a0))),prefix32_LG_RMS=np.sqrt(np.einsum('n,kn->k',W,z[:,:,0]**2)).tolist(),prefix32_delta_L_RMS=np.sqrt(np.einsum('n,kn->k',W,z[:,:,1]**2)).tolist(),prefix32_gradient_norm_RMS=np.sqrt(np.einsum('n,kn->k',W,z[:,:,2])).tolist(),prefix32_psi_RMS=np.sqrt(np.einsum('n,kn->k',W,z[:,:,3]**2)).tolist()))
  print(rows[-1],flush=True)
 (OUT/'R5_GAUSSIAN_INVERSE_COMPONENT_FIXTURE.json').write_text(json.dumps(dict(scope='same rules prefix32 mathematical fixture, not independent or rigorous integral',rows=rows),indent=2)+'\n')
