"""No force normalization: source-only derivative IBP bound.
Diagnostics for Cauchy transfer through Gibbs density L2, no certified integral.
"""
from mh_weak_B_gate_source_conditional import *
from mh_weak_B_gate_source_comparison import *
def run(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));rows=[]
 for b in (1.7,1.8,2.0):
  vals=[];weights=[]
  for z in Z:
   x=realvec(z)/np.sqrt(K+b);G,f,U=model(x);m=x-h*G
   W2,P2,_=Wsource(x,m,f);P,L,R,_,_=derivative(x,m,f)
   weights.append(np.exp(-U+.5*dot(x,(K+b)*x)))
   vals.append([math.sqrt(W2)*P,math.sqrt(P2)*P,math.sqrt(W2)*L,math.sqrt(W2)*R,W2*L*L,W2*R*R,W2*P*P])
  a=np.array(vals);w=np.asarray(weights);w=w/w.mean();v=a*w[:,None]
  # CV bound 0.673353342 is established only for b=1.8.
  cs=(math.sqrt(1+.673353342**2)*math.sqrt(a[:,6].mean())) if b==1.8 else None
  # Separate local and residual polynomial products for exact Wick integration.
  cssplit=(math.sqrt(1+.673353342**2)*(math.sqrt(a[:,4].mean())+math.sqrt(a[:,5].mean()))) if b==1.8 else None
  rr=dict(root=root,b=b,n=len(a),weighted_means=v.mean(0).tolist(),gaussian_means=a.mean(0).tolist(),gaussian_sd=a.std(0).tolist(),CS_diagnostic=cs,CS_split_diagnostic=cssplit)
  rows.append(rr);print(rr,flush=True)
 return rows
if __name__=='__main__':
 out=dict(scope='true source IBP bound, numerical feasibility of density L2 transfer; not strict',rows=run(62071,9)+run(62072,9))
 (HERE/'MH_WEAK_B_GATE_SOURCE_POLYNOMIAL_FEASIBILITY.json').write_text(json.dumps(out,indent=2)+'\n')
