from mh_weak_B_gate_source_conditional import *
def run(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));rows=[]
 for z in Z:
  x=realvec(z)/np.sqrt(K+1.8);Gx,f,_=model(x);m=x-h*Gx
  Wt,_,_=Wsource(x,m,f)
  F=field(f);M=field(m)
  A0=proj(F*(M*M+vv));B0=proj(M**3+3*vv*M)
  aa=[math.sqrt(dot(A0,A0)),projchaosnorm(2*F*M,1),projchaosnorm(F,2)]
  bb=[math.sqrt(dot(B0,B0)),projchaosnorm(3*(M*M+vv),1),projchaosnorm(3*M,2),projchaosnorm(np.ones_like(M),3)]
  A4=sum(3**(j/2)*u for j,u in enumerate(aa));B4=sum(3**(j/2)*u for j,u in enumerate(bb))
  q=h*A4*B4/24
  # Polynomial relaxation of q^2 using Cauchy weights algebraically.
  rows.append([Wt*q*q,Wt*(h/24)**2*len(aa)*len(bb)*sum(3**j*u*u for j,u in enumerate(aa))*sum(3**j*u*u for j,u in enumerate(bb))])
 a=np.array(rows);v=np.sqrt(a.mean(0));print(root,v,flush=True);return dict(root=root,n=len(a),L2=v.tolist())
if __name__=='__main__':
 out=dict(scope='numerical source moment upper-envelope feasibility, no certificate',rows=[run(k,9)for k in (62101,62102)])
 (HERE/'MH_WEAK_B_GATE_QUINTIC_POINT_BOUND.json').write_text(json.dumps(out,indent=2)+'\n')
