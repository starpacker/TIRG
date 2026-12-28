"""Score-free observable Hodge upper: population identity, old static diagnostic only.
No new acquisitions, no time-order use, no gate certification."""
from static_projected_current_source_frozen import *
from static_transverse_characteristic_witness import orbit
def setup2(cam):
 n=ns[cam]; k=abs(np.array(n))
 C=sy.expand(sy.prod((z[i] if n[i]>0 else sy.conjugate(z[i]))**int(k[i]) for i in range(3)))
 # symmetry-invariant scalar real potential, include phase real/imag before frozen regression.
 F=rr+[r*r for r in rr]+[rr[a]*rr[b] for a,b in [(0,1),(0,2),(1,2)]]+[sy.re(C),sy.im(C)]
 V=[[sy.expand(D[j//2]*sy.diff(f,x[j])) for j in range(6)] for f in F]
 E=[[noise_average(v) for v in row] for row in V]
 pairs=[(i,j)for i in range(len(F))for j in range(i,len(F))]
 Gm=[noise_average(sum(V[i][j]*V[k][j]/G[j//2] for j in range(6)))for i,k in pairs]
 return (len(F),pairs,sy.lambdify(x,sum(E,[]),modules='numpy',cse=True),sy.lambdify(x,Gm,modules='numpy',cse=True))
def ev(M,X,B,cam,pre,op):
 ids,_=pre;z=(X[:,ids]/S).reshape(-1,3);b=(B[:,ids]/S).reshape(-1,3)
 xx=np.stack([z.real,z.imag],axis=-1).reshape(-1,6);bb=np.stack([b.real,b.imag],axis=-1).reshape(-1,6)
 N,pairs,Ef,gram=op
 E=pack(Ef,xx).reshape(-1,N,6);bb=bb/np.repeat(G,2)**.5
 cross=np.einsum('nki,ni->nk',E/np.repeat(G,2)**.5,bb);base=(bb**2).sum(1)
 gm=pack(gram,xx);Gm=np.zeros((len(xx),N,N))
 for j,(a,b)in enumerate(pairs):Gm[:,a,b]=Gm[:,b,a]=gm[:,j]
 return base.reshape(len(X),-1).mean(1),cross.reshape(len(X),-1,N).mean(1),Gm.reshape(len(X),-1,N,N).mean(1)
def score(a,w):
 base,c,g=a
 return float(np.mean(base-2*c@w+np.einsum('i,...ij,j->...',w,g,w)))
def main():
 ops={c:setup2(c) for c in CAM};rows=[]
 eig=D/G;factor=(eig.max()+eig.min())**2/(4*eig.max()*eig.min())
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre={cam:orbit(M,cam)for cam in CAM};raw=[];hashes=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];hashes.append(rec['sha256']);d=np.load(f)['snapshots'];levs=[]
   for level in (0,1):
    X=d[level];flat=X.reshape(-1,M.N);part={cam:[] for cam in CAM}
    for j in range(0,len(flat),16):
     Y=flat[j:j+16];b=drift(M,Y)
     for cam in CAM:part[cam].append(ev(M,Y,b,cam,pre[cam],ops[cam]))
    levs.append({cam:tuple(np.concatenate([v[k]for v in part[cam]]).reshape(X.shape[:2]+sh).swapaxes(0,1)for k,sh in enumerate(((),(ops[cam][0],),(ops[cam][0],ops[cam][0])))) for cam in CAM})
   raw.append(levs)
  for i,seed in enumerate(SEEDS[R]):
   for cam in CAM:
    a=raw[1-i][1][cam];m=a[1].mean((0,1));g=a[2].mean((0,1));diag=np.sqrt(np.diag(g));w=np.linalg.solve(g/(diag[:,None]*diag[None,:])+1e-8*np.eye(len(diag)),m/diag)/diag
    for level in (0,1):
     aa=raw[i][level][cam];q=20*factor*score(aa,w);q0=20*factor*aa[0].mean();jk=np.array([20*factor*score(tuple(np.delete(v,k,axis=0)for v in aa),w)for k in range(aa[0].shape[0])]);se=float(np.sqrt((len(jk)-1)*((jk-jk.mean())**2).mean()))
     r=dict(R=R,seed=seed,camera=cam,level=['coarse','fine'][level],hash=hashes[i],coefficient_upper_nominal=q,uncontrolled=q0,chain_SE=se,weights=w.tolist());rows.append(r);print(R,seed,cam,level,q,q0,se,flush=True)
 (P/'STATIC_OBSERVER_HODGE_UPPER.json').write_text(json.dumps(dict(scope='old approved unordered finite-step static snapshots, population upper identity but nominal data estimate only; independent root scalar potential regression; no new data',metric_factor=float(factor),rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
