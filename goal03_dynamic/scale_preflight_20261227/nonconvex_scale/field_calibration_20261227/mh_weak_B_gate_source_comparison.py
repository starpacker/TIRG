"""Feasibility for a strict Gaussian-comparison integral of source-only envelope.
All nodes mathematical; no source acquisition or strict population claim."""
from mh_weak_B_gate_source_conditional import *
def run(root,N=512):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(int(math.log2(N))))
 rows=[]
 for b in (1.2,1.7,2.2,2.7,3.2):
  vals=[]
  cap=math.exp(.5*np.log((K+1.7)/(K+b)).sum()+1.5*max(b-1,0)**2)/.7532717187253563
  for z in Z:
   x=realvec(z)/np.sqrt(K+b);G,f,U=model(x);m=x-h*G
   W2,P2,_=Wsource(x,m,f);P,L,R,_,_=derivative(x,m,f)
   vals.append([math.sqrt(P2)*P,P2,P*P,math.sqrt(P2)*L,math.sqrt(P2)*R])
  vals=np.array(vals);v=vals.mean(0)
  rr=dict(root=root,precision=b,n=N,cap=cap,raw_gaussian_mean=v[0],cap_mean=cap*v[0],cap_CS=cap*math.sqrt(v[1]*v[2]),cap_local=cap*v[3],cap_remainder=cap*v[4],gaussian_mean_P2=v[1],gaussian_mean_derivative2=v[2])
  rows.append(rr);print(rr,flush=True)
 return rows
if __name__=='__main__':
 results=run(62061)
 (HERE/'MH_WEAK_B_GATE_SOURCE_COMPARISON.json').write_text(json.dumps(dict(scope='numerical feasibility of analytic Gaussian comparison; no certified expectation',rows=results),indent=2)+'\n')
