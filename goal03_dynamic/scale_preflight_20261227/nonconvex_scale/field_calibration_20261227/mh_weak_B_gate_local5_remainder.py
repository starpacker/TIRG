"""Actual nonlinear-proposal remainder against linear proposal local5 polynomial.
Pointwise conditional Gaussian algebra; population numbers are diagnostics only."""
from mh_weak_B_gate_source_conditional import *
def no_bilocal(x,m,f):
 X=field(x);M=field(m);F=field(f);QF=field(Q*f);QQF=field(Q*Q*f);QM=field(Q*m)
 p3=F/6-h*QF/12;p2=-F*X/4;p1=-h*QQF/2;p0=F*X**3/12;t=-h*F/4
 a0=p0+p1*M+p2*(M*M+vv)+p3*(M**3+3*vv*M)+t*((M*M+vv)*QM+2*M*cq)
 a1=p1+2*M*p2+3*(M*M+vv)*p3+t*(2*M*QM+2*cq)
 b1=t*(M*M+vv);a2=p2+3*M*p3+t*QM;b2=t*2*M;a3=p3;b3=t
 return a0,[a1,a2,a3],[b1,b2,b3]
def run(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));rows=[]
 for z in Z:
  x=realvec(z)/np.sqrt(K+1.8);Gx,f,_=model(x);mt=x-h*Gx;ml=(1-h*Q)*x
  Wt,_,(A,b,V)=Wsource(x,mt,f);Wl,_,(a,bb,Vl)=Wsource(x,ml,f)
  assert np.max(abs(V-Vl))<1e-14
  Wdiff=(A-a)**2+np.sum((b-bb)**2)
  _,L,R,_,(t0,ta,tb,*_)=derivative(x,mt,f)
  l0,la,lb=no_bilocal(x,ml,f);Ll,_=local_norm(l0,la,lb)
  D,_=local_norm(t0-l0,[a-b for a,b in zip(ta,la)],[a-b for a,b in zip(tb,lb)])
  rows.append([Wdiff*Ll**2,Wt*D**2,Wt*R**2,Wl*Ll**2])
 a=np.array(rows);v=a.mean(0);r=dict(root=root,n=len(a),mean_squared=v.tolist(),L2=np.sqrt(v).tolist(),remainder_triangle=float(np.sqrt(v[:3]).sum()))
 print(r,flush=True);return r
if __name__=='__main__':
 out=dict(scope='true nonlinear drift plus quintic versus reference local5, numerical feasibility only',rows=[run(r,9)for r in (62081,62082)])
 (HERE/'MH_WEAK_B_GATE_LOCAL5_REMAINDER.json').write_text(json.dumps(out,indent=2)+'\n')
