from mh_weak_B_gate_local5_remainder import *
def run(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));rows=[]
 for z in Z:
  x=realvec(z)/np.sqrt(K+1.8);Gx,f,_=model(x);mt=x-h*Gx;ml=(1-h*Q)*x
  Wt,_,_=Wsource(x,mt,f);Wl,_,_=Wsource(x,ml,f)
  _,L,R,_,(t0,ta,tb,*_)=derivative(x,mt,f)
  d0,da,db=no_bilocal(x,mt,f);l0,la,lb=no_bilocal(x,ml,f)
  D,_=local_norm(d0-l0,[a-b for a,b in zip(da,la)],[a-b for a,b in zip(db,lb)])
  Qm,_=local_norm(t0-d0,[a-b for a,b in zip(ta,da)],[a-b for a,b in zip(tb,db)])
  rows.append([Wt*D**2,Wt*Qm**2,Wt*R**2])
 a=np.array(rows);q=np.sqrt(a.mean(0));print(root,q,q.sum(),flush=True);return dict(root=root,n=len(a),L2=q.tolist(),sum=float(q.sum()))
if __name__=='__main__':
 out=dict(scope='diagnostic split actual nonlinear mean perturbation versus quintic',rows=[run(k,9)for k in (62091,62092)])
 (HERE/'MH_WEAK_B_GATE_REMAINDER_SPLIT.json').write_text(json.dumps(out,indent=2)+'\n')
