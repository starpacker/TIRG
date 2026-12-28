"""Independent actual FFT directional derivative fixture for signed half-skew curl control."""
from passive_R5_K1_curvature import *
from fn_history_signed_conditional.a_hodge_flux_v1.a_hodge_vector_evaluate import high_form
ctx=context();M,ex,K,m,s,S2,neg,old,rots=ctx
p0=np.asarray(M.keys);K=np.array(K);X=(np.cos(K*.16)*.013+1j*np.sin(p0@np.array([.42,.63,.79]))*.009)[None,:]
assert np.max(abs(X-X[:,::-1].conj()))<1e-14
B=drift(M,X);_,beta=decompose(M,X,B);V=high_form(X,(K+float(m))*X);V[:,M.i0]=0
out=[]
for i in range(3):
 C,_=construct(ctx,i);S=[float(x)**.5 for x in S2];rows=[];F=[];H=[];W=[]
 for ro in rots:
  ff=(ro[i],neg(ro[i]));f=np.zeros(M.N,complex);h=np.zeros(M.N,complex)
  for p in ff:f[p]=X[0,p]/S[i]**2
  for hh in ((neg(ro[0]),ro[1],ro[2]),(ro[0],neg(ro[1]),neg(ro[2]))):
   for j,q in enumerate(hh):h[neg(q)]+=np.prod(X[0,list(hh[:j]+hh[j+1:])])/(2*np.prod(S))
  a=(K[ro[i]]+float(m))/sum(K[k]+float(m)for k in ro)
  w=-a*h.copy();w[list(ff)]+=h[list(ff)]
  F.append(f);H.append(h);W.append(w*2/S[i]**2)
 F=np.asarray(F);H=np.asarray(H);W=np.asarray(W);eps=1e-5
 def beta(Q):
  _,v=decompose(M,Q,drift(M,Q));return v
 # batches of four to avoid oversized Fourier arrays
 cd=[]
 for j in range(0,len(F),4):
  a=F[j:j+4];b=H[j:j+4];w=W[j:j+4]
  Jh=(beta(X+eps*b)-beta(X-eps*b))/(2*eps)
  Jf=(beta(X+eps*a)-beta(X-eps*a))/(2*eps)
  cd.extend((np.sum(a.conj()*Jh-b.conj()*Jf,1)+np.sum(w.conj()*V,1)).real)
 direct=float(np.mean(cd));exact=sum(float(c)*np.prod(X[0,list(t)])for t,c in C.items())
 err=float(abs(direct-exact));assert err<1e-10,(i,direct,exact,err)
 out.append(dict(pair=[2,4,5][i],FFT_directional_raw=direct,exact_poly=float(exact.real),abs_error=err));print(out[-1],flush=True)
(HERE/'R5_K1_FIXTURE.json').write_text(json.dumps(dict(scope='deterministic conjugate Fourier state vs actual FFT active derivative, no new acquisition',rows=out),indent=2)+'\n')
