from mh_weak_B_gate_source_conditional import *
from fractions import Fraction as Fq
vr=sum((1-Fq(1,1000)*int(q))**2/(Fq(int(k))+Fq(18,10))+Fq(1,500)for q,k in zip(Q,K))
vref=float(vr)
def chaos_A(F,M):
 return np.array([dot(proj(F*(M*M+vv)),proj(F*(M*M+vv))),3*projchaosnorm(2*F*M,1)**2,9*projchaosnorm(F,2)**2])
def chaos_B(M,normal=False):
 z=vv-vref if normal else vv
 B0=proj(M**3+3*z*M)
 return np.array([dot(B0,B0),3*projchaosnorm(3*(M*M+z),1)**2,9*projchaosnorm(3*M,2)**2,27*projchaosnorm(np.ones_like(M),3)**2])
def run(root,lg):
 Z=ndtri(qmc.Sobol(123,scramble=True,seed=root).random_base2(lg));rows=[]
 for z in Z:
  x=realvec(z)/np.sqrt(K+1.8);Gx,f,_=model(x);mt=x-h*Gx;ml=(1-h*Q)*x
  Wt,_,_=Wsource(x,mt,f);Wl,_,_=Wsource(x,ml,f);F=field(f);Mt=field(mt);Ml=field(ml);E=Mt-Ml
  At=chaos_A(F,Mt);Al=chaos_A(F,Ml);Bt=chaos_B(Mt);Bl3=chaos_B(Ml,True)
  ad0=proj(F*(2*Ml*E+E*E));Ad=dot(ad0,ad0)+3*projchaosnorm(2*F*E,1)**2
  bd0=proj((Mt**3-Ml**3)+3*vv*E);Bd=dot(bd0,bd0)+3*projchaosnorm(3*(Mt*Mt-Ml*Ml),1)**2+9*projchaosnorm(3*E,2)**2
  # residual Wt*Q3(yref) and difference of quintic A,B.
  rows.append([Wt*(h/24)**2*Al.sum()*Bl3.sum(),Wt*(h/24)**2*Ad*Bt.sum(),Wt*(h/24)**2*Al.sum()*Bd, Wl*(h/24)**2*Al.sum()*Bl3.sum()])
 a=np.array(rows);m=a.mean(0);v=np.sqrt(m);print(root,v,float(v[:3].sum()),flush=True);return dict(root=root,n=len(a),reference_variance=float(vref),mean_sq=m.tolist(),L2=v.tolist(),sum=float(v[:3].sum()))
if __name__=='__main__':
 out=dict(scope='linear Gaussian B3 Wick split, vector Mehler conditional bounds; mathematical diagnostic only',reference_variance=float(vref),variance_rational=[vr.numerator,vr.denominator],rows=[run(k,9)for k in (62121,62122)])
 (HERE/'MH_WEAK_B_GATE_QUINTIC_SPLIT.json').write_text(json.dumps(out,indent=2)+'\n')
