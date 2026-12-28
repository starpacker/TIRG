"""Exact symmetric accepted-edge midpoint identity and B witness Gaussian IBP.
Static mathematical Gaussian quadrature, not a population sign estimate."""
from mh_weak_B_one_edge_gate_split import *
# imports from split may overwrite a, use explicit .7
def Udot(m,v):
 xx=m[:,triidx];vv=v[:,triidx];out=np.zeros(len(m))
 for l in range(3):
  p=(l+1)%3;q=(l+2)%3
  out+=C0float[l]*(xx[:,:,p]*xx[:,:,q]*vv[:,:,l]-xx[:,:,l]*(xx[:,:,p]*vv[:,:,q]+xx[:,:,q]*vv[:,:,p])).real.mean(1)
 return out
C0float=np.array([float(c)for c in C])*zeta # C from short_time_selection is rational frozen c
def midparts(x,y,Gx,Gy,fx,fy,Ux,Uy):
 m=(x+y)/2;d=y-x;Gm,fm,Um,_=model(m)
 # signed full MH ratio of source pair
 ell=Ux-Uy-np.sum(abs(x-y+h*Gy)**2,axis=1)/(4*h)+np.sum(abs(y-x+h*Gx)**2,axis=1)/(4*h)
 al=np.exp(np.minimum(0.,ell));D=field(d);M=field(m);X=field(x);Y=field(y)
 Hmd=Q[None]*d+proj(M*M*D)/2
 HxG=Q[None]*Gx+proj(X*X*field(Gx))/2;HyG=Q[None]*Gy+proj(Y*Y*field(Gy))/2
 d4=proj(D**3);t3=proj(M*D**2)
 ellgrad=t3/4-h*(HxG+HyG)/4
 gradL=Hmd/4+d4/32-h*(HyG-HxG)/8-np.sign(ell)[:,None]*ellgrad/2
 # Exact midpoint accepted log RN check
 l0=np.sum((d.conj()*Hmd).real,axis=1)/8+np.mean(D**4,axis=(1,2,3))/128-h*(np.sum(abs(Gx)**2,axis=1)+np.sum(abs(Gy)**2,axis=1))/8
 med=l0-abs(ell)/2
 directlog=-Ux+Um-np.sum(abs(d+h*Gx)**2,axis=1)/(4*h)+np.sum(abs(d)**2,axis=1)/(4*h)+np.minimum(0.,ell)
 # exact midpoint log gate and gradient finite diff are tested separately.
 ellmid=np.mean(M*D**3,axis=(1,2,3))/12+h*(np.sum(abs(Gx)**2,axis=1)-np.sum(abs(Gy)**2,axis=1))/4
 lin=Udot(m,d);dd=d[:,triidx];w3=sum(C0float)/4*np.mean((dd[:,:,0]*dd[:,:,1]*dd[:,:,2]).real,axis=1);W0=lin+w3
 tf=.5*vecdot(fx,d+h*Gx);tr=.5*vecdot(fy,-d+h*Gy);fmD=vecdot(fm,d);r3=tf-tr-fmD
 Tmid=Udot(m,fm);Tx=Udot(x,fx)
 # first midpoint Gaussian IBP along U(m), with no force derivative or gate second derivative.
 terms=np.stack((al*Tx,al*Tmid,al*fmD*Udot(m,gradL),al*fmD*w3/(2*h),al*r3*W0/(2*h),al*(tf-tr)*W0/(2*h)),axis=1)
 return terms,np.max(abs(med-directlog)),np.max(abs(ellmid-ell))
def run(root,lg):
 Z=ndtri(qmc.Sobol(246,scramble=True,seed=root).random_base2(lg));sw=0.;mu=np.zeros(6);sq=mu.copy();er=[]
 for st in range(0,len(Z),32):
  zz=Z[st:st+32];x=realvec(zz[:,:123])/np.sqrt(Q+.7)[None];G,f,U,quart=model(x)
  y=x-h*G+math.sqrt(2*h)*realvec(zz[:,123:]);Gy,fy,Uy,_=model(y)
  v,e1,e2=midparts(x,y,G,Gy,f,fy,U,Uy);w=np.exp(.7*np.sum(abs(x)**2,axis=1)/2-quart/24)
  mu+=w@v;sq+=w@(v*v);sw+=sum(w);er.append((e1,e2))
 mu/=sw;sq/=sw
 return dict(root=root,nodes=len(Z),means=mu.tolist(),SD=np.sqrt(np.maximum(0,sq-mu*mu)).tolist(),midpoint_sum=float(sum(mu[1:5])),direct=float(mu[-1]),max_exact_log_identity_error=max(x[0]for x in er),max_ell_mid_identity_error=max(x[1]for x in er))
if __name__=='__main__':
 out=[]
 for root in (72501,72502):
  r=run(root,12);out.append(r);print(r,flush=True)
  (HERE/'MH_WEAK_B_MIDPOINT_GATE.json').write_text(json.dumps(dict(scope='exact symmetric accepted midpoint algebra; mathematical static integration development only, no population finite-step sign',labels=['accepted source T','accepted midpoint T','first midpoint IBP visible-gate correction','pure cubic wedge correction','score residual times wedge','direct J/h'],runs=out),indent=2)+'\n')
