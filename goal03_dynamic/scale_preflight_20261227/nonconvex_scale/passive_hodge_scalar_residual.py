"""Exact scalar residual identity for passive gradient corrections, floating data diagnostic."""
from passive_mehler_potential import *
def run(seed=202612270620,n=256):
 rng=np.random.default_rng(seed);X,p=sample(rng,n);Q=Potential(3.5);t=time.time();b,B,DB,Bz,F=calc_b(X);C=Q.C(X)
 h0,dh0=Q.h0(X);h1,dh1=Q.h1(X)
 r0=dot(b-dh0,C);r1=-dot(dh1,C);R1=-Q.F1C_jacobi(X)
 # independent full-coordinate divergence of R1 on one actual field, polynomial degree≤6 exact centered 6-th order stencil
 xx=X[:1];eps=.01;dirs=[]
 for i in range(i0):
    v=np.zeros(N,complex);v[i]=v[N-1-i]=1/np.sqrt(2);dirs.append(v)
    v=np.zeros(N,complex);v[i]=1j/np.sqrt(2);v[N-1-i]=-1j/np.sqrt(2);dirs.append(v)
 v=np.zeros(N,complex);v[i0]=1;dirs.append(v);dirs=np.array(dirs)
 nodes=np.array([-3,-2,-1,1,2,3]);weights=np.linalg.solve(np.array([nodes.astype(float)**k for k in range(6)]),np.array([0,1,0,0,0,0.]))
 div=0
 for u,w in zip(nodes,weights):
    r=-Q.F1C_jacobi(xx+eps*u*dirs);div+=w*dot(dirs,r).sum()/eps
 check=div+dot(R1[:1],B[:1])[0];err=abs(check-r1[0]);assert err<1e-6
 out=dict(scope='original passive Gibbs fields; exact scalar residual identities evaluated floating, no numerical certificate',seed=seed,n=n,proposals=p,mass=Q.m,r0=stats(r0),r1=stats(r1),R1=stats(np.linalg.norm(R1,axis=1)),independent_divergence_error=float(err),elapsed=time.time()-t)
 (here/'passive_hodge_scalar_residual.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':run()
