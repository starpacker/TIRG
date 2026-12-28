"""Direct independent Fourier gradient contraction check for mixed readout."""
from interacting_readout_mixed_static import *
ctx=context();M,ex,K,m,s,S2,neg,old,rots=ctx;P0=construct(ctx);K=np.asarray(K);lam=K+float(m);g=float(M.g);W=M.keys;N=M.N
X=.012*np.cos(K*.121)+1j*.009*np.sin(W@np.array([.71,.29,.63]));assert np.max(abs(X-X[::-1].conj()))<1e-14
B=np.zeros((N,N),complex)
for k in range(N):
 for l in range(N):
  q=M.idx.get(tuple(-W[k]-W[l]))
  if q is not None:B[k,l]=2*g*(K[k]-K[l])/(lam[k]+lam[l]+lam[q])*X[q]
assert np.max(abs(B+B.T))<1e-14
@lru_cache(None)
def en(p):
 ids=np.array([M.idx.get(tuple(W[p]-w),-1)for w in W]);a=np.zeros(N,complex);ii=ids>=0;a[ii]=-X[ids[ii]]
 # derivative with respect X_q is -X_{p-q}; physical gradient index neg(q)
 E=.5*np.dot(a,X);return E,a[::-1]
def gradX(p):
 z=np.zeros(N,complex);z[neg(p)]=1.;return z
def bil(a,b):return -(b @ B @ a)
raw=((1,0,0),(1,1,0),(1,2,0));vs=[]
for perm in permutations(range(3)):
 for sg in product((-1,1),repeat=3):
  a,b,c=[M.idx[tuple(sg[j]*p[perm[j]]for j in range(3))]for p in raw];b=neg(b)
  ea,ga=en(a);ec,gc=en(c);eb,gb=en(b)
  U=X[c]*gradX(a)+X[a]*gradX(c);V=2*X[b]*gradX(b)
  Up=ga*X[c]+ea*gradX(c)+gradX(a)*ec+X[a]*gc;Vp=2*(gradX(b)*eb+X[b]*gb)
  vs.append(bil(Up,V)+bil(U,Vp))
direct=sum(vs)/len(vs);poly=sum(float(z)*np.prod(X[list(t)])for t,z in P0.items());err=float(abs(direct-poly));assert err<1e-12,(direct,poly,err)
out=dict(scope='independent direct complex gradient/antisymmetric tensor contraction on deterministic real Fourier state',direct=float(direct.real),poly=float(poly.real),abs_error=err)
(HERE/'R5_INTERACTING_READOUT_MIXED_FIXTURE.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
