"""Independent same-held sample replay, finite-dimensional derivative audit."""
import physical_weak_score_galerkin as new
import physical_weak_score_galerkin_v1 as old
import numpy as np,json,time
from pathlib import Path
here=Path(__file__).resolve().parent
rng=np.random.default_rng(202612270609);X,p=new.sample(rng,1024)
results=[]
for source,module in [('physical_weak_score_galerkin.json',old),('physical_weak_score_galerkin_v2.json',new)]:
    r=json.loads((here/source).read_text());c1=np.array(r['h_coeff']);c2=np.array(r['ell_coeff'])
    outputs=[]
    for x in np.array_split(X,32):
        b,B,odd,even=module.features(x);h,dh,Lh=module.apply(odd,c1);ell,de,Le=module.apply(even,c2);d=np.sum((b.conj()*B).real,axis=1);s=np.sum(((b-dh).conj()*dh).real,axis=1)
        outputs.append(np.c_[d,d-Lh,s-Le])
    A=np.concatenate(outputs);results.append(dict(source=source,d=module.stats(A[:,0]),r1=module.stats(A[:,1]),r2_trial=module.stats(A[:,2])))
# Complete orthonormal real directions of Hermitian Fourier coordinates
N=new.N;i0=new.i0;dirs=[]
for i in range(i0):
    u=np.zeros(N,complex);u[i]=u[N-1-i]=1/np.sqrt(2);dirs.append(u)
    u=np.zeros(N,complex);u[i]=1j/np.sqrt(2);u[N-1-i]=-1j/np.sqrt(2);dirs.append(u)
u=np.zeros(N,complex);u[i0]=1;dirs.append(u);dirs=np.array(dirs);assert len(dirs)==N
assert np.max(abs((dirs@dirs.conj().T).real-np.eye(N)))<1e-14
x=X[0:1];b,B,odd,even=new.features(x);delta=.001
ys=np.concatenate([x+delta*dirs,x-delta*dirs]);parts=[new.features(xx)for xx in np.array_split(ys,8)]
out=[]
for ix,F in [(2,odd),(3,even)]:
    a=np.concatenate([part[ix][0]for part in parts]);fd=(a[:N]-a[N:])/(2*delta);cur=F[1][0]@dirs.conj().T;ana=cur.real.T;lap=np.sum((a[:N]+a[N:]-2*F[0][0])/delta**2,axis=0);lap_ana=F[2][0]-np.einsum('fi,i->f',F[1][0].conj(),B[0]).real
    out.append(dict(max_relative_directional_error=float(np.max(abs(fd-ana)/(1+abs(ana)))),max_relative_laplacian_error=float(np.max(abs(lap-lap_ana)/(1+abs(lap_ana))))))
out=dict(scope='floating finite-difference physical R3 derivative audit and new common held rejection sample; no certificate',seed=202612270609,held=len(X),proposals=p,common_held=results,derivatives=out)
(here/'audit_physical_weak_score.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
