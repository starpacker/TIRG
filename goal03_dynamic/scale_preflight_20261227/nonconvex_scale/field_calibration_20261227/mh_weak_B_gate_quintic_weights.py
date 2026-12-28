"""Freeze positive Cauchy weights for polynomialization of quintic envelope.
Mathematical development QMC only; independent numerical replay distinct roots."""
from mh_weak_B_gate_source_conditional import *
from fractions import Fraction
def matrix(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));mat=np.zeros((3,4));direct=[]
 for z in Z:
  x=realvec(z)/np.sqrt(K+1.8);Gx,f,_=model(x);m=x-h*Gx
  Wt,_,_=Wsource(x,m,f);F=field(f);M=field(m)
  A0=proj(F*(M*M+vv));B0=proj(M**3+3*vv*M)
  aa=np.array([dot(A0,A0),3*projchaosnorm(2*F*M,1)**2,9*projchaosnorm(F,2)**2])
  bb=np.array([dot(B0,B0),3*projchaosnorm(3*(M*M+vv),1)**2,9*projchaosnorm(3*M,2)**2,27*projchaosnorm(np.ones_like(M),3)**2])
  mat+=Wt*(h/24)**2*np.outer(aa,bb)
  direct.append(Wt*(h/24)**2*(np.sqrt(aa).sum()*np.sqrt(bb).sum())**2)
 return mat/len(Z),math.sqrt(np.mean(direct))
def rational_weights(v):
 a=np.maximum(1,np.rint(v*10000)).astype(int);a[np.argmax(a)]+=10000-int(a.sum());assert min(a)>0
 return a
def main():
 M,d=matrix(62111,9);b=np.ones(4)/4
 for _ in range(100):
  a=np.sqrt((M/b[None,:]).sum(1));a/=a.sum()
  b=np.sqrt((M/a[:,None]).sum(0));b/=b.sum()
 ar=rational_weights(a);br=rational_weights(b);ap=ar/10000;bp=br/10000
 rows=[]
 for root in (62112,62113):
  q,base=matrix(root,9);bound=math.sqrt(np.sum(q/ap[:,None]/bp[None,:]));rows.append(dict(root=root,mat=q.tolist(),direct=base,polynomial_bound_diagnostic=bound))
 out=dict(scope='frozen rational Cauchy weight construction; numerical QMC only, not polynomial moment certificate',training_root=62111,integer_weight_denominator=10000,A_weights=ar.tolist(),B_weights=br.tolist(),training_mat=M.tolist(),training_nonpoly=d,independent_rows=rows)
 print(out,flush=True);(HERE/'MH_WEAK_B_GATE_QUINTIC_WEIGHTS.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
