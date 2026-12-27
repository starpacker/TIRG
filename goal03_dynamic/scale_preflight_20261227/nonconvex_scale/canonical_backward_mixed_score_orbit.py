"""Auxiliary Gaussian signed R1+R0 J diagnostic; no actual passive/active path purchases.
Exact stationary OU grid coupled to Brownian increments, left Itô/drift quadrature paired."""
from canonical_backward_mixed_export import *
import fixed_witness_wick_resolvent as wick
wick.raw_wick=lru_cache(maxsize=12000)(wick.raw_wick.__wrapped__)
def read(path):
    G={};f=path.open();n,t=f.readline().split()
    for _ in range(int(n)):
       a=list(map(int,f.readline().split()));past=tuple(zip(a[2::2],a[3::2]));p={}
       for _ in range(a[1]):
          row=f.readline().split();p[tuple(map(int,row[2:]))]=float(row[1])
       G[past]=wick.raw_poly(p)
    f.close();return G
def residual(G,film,t):
    X=film[t];C=D(X);ans=np.zeros(len(X))
    for p,P in G.items():
       g=np.ones(len(X),complex)
       for s,i in p:g*=film[.004*s][:,i]
       dr=np.zeros(len(X),complex)
       for r in range(1,max(map(len,P))+1):
          ww=[w for w,c in P.items()if len(w)==r]
          for j in range(0,len(ww),256):
             w=ww[j:j+256];ix=np.array(w,int);a=X[:,ix];v=C[:,ix]
             # prefix/suffix product, avoid division by near-zero components
             z=np.zeros(a.shape[:2],complex)
             for k in range(r):z+=v[:,:,k]*np.prod(a[:,:,[l for l in range(r)if l!=k]],axis=-1)
             dr+=z@np.array([P[u]for u in w])
       ans+=(dr*g).real
    return ans
def run(seed=202612270795,n=48,t=.013,h=.00025):
    st=time.time();rng=np.random.default_rng(seed);qg=K+1.5
    X=realnoise(rng,n,N)/np.sqrt(qg);film={0.:X.copy()};J=np.zeros((2,n));B0=None;DW=None;D0=None
    a=np.exp(-qg*h);sig=np.sqrt(-np.expm1(-2*qg*h)/qg);c=np.sqrt(2)*(-np.expm1(-qg*h))/qg/sig;w=np.sqrt(np.maximum(h-c*c,0))
    for j in range(round(t/h)):
       Z=realnoise(rng,n,N);Y=realnoise(rng,n,N);dw=c*Z+w*Y
       F,KF=M.field(np.stack([X,K*X]));B=bc(X,F,KF);C=.5*X-M.modes(F**3)/6
       DD=dot(B,C)
       J[1]+=dot(B,dw)/np.sqrt(2)-h*DD/2
       if not j%2:B0=B;D0=DD;DW=dw.copy()
       else:J[0]+=dot(B0,DW+dw)/np.sqrt(2)-h*D0
       X=a*X+sig*Z
       tick=j+1
       if tick%round(.004/h)==0:film[.004*(tick//round(.004/h))]=X.copy()
    film[t]=X;P0=read(here/f'canonical_backward_groups_{t:.3f}.dat');P1=read(here/f'canonical_backward_mixed_groups_{t:.3f}.dat')
    raw0=residual(P0,film,t);raw1=residual(P1,film,t);R0=np.zeros(n);R1=np.zeros(n)
    kk=np.array(M.keys);rot=[]
    for p in permutations(range(3)):
       for signs in product([-1,1],repeat=3):
          rot.append(np.array([M.idx[tuple(k)]for k in kk[:,p]*signs]))
    for j,ix in enumerate(rot):
       f={u:x[:,ix]for u,x in film.items()}
       R0+=residual(P0,f,t)/len(rot);R1+=residual(P1,f,t)/len(rot)
       if j%8==7:print('orbit',j+1,len(rot),time.time()-st,flush=True)
    def rms(x):return float(np.sqrt(np.mean(x*x)))
    R=R0[None,:]*J;C=R+R1[None,:]
    out=dict(scope='auxiliary Gaussian orbit-averaged scalar expectation screen, only legitimate for invariant outer factor; no population or quadrature bound',raw_R0_RMS=rms(raw0),raw_R1_RMS=rms(raw1),raw_signed_sum_RMS=rms(raw0*J[1]+raw1),orbit_size=len(rot),seed=seed,n=n,t=t,h=[2*h,h],R0_RMS=rms(R0),R1_RMS=rms(R1),J_RMS=[rms(x)for x in J],R0J_RMS=[rms(x)for x in R],signed_sum_RMS=[rms(x)for x in C],R0J_R1_correlation=[float(np.corrcoef(x,R1)[0,1])for x in R],J_grid_RMS_difference=rms(J[0]-J[1]),product_grid_RMS_difference=rms(R[0]-R[1]),elapsed=time.time()-st)
    (here/'canonical_backward_mixed_score_orbit_013.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
