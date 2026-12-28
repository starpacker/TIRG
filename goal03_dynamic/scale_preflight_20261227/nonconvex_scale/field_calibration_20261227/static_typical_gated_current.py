"""Existing unordered static roots only: typical |mean noisy coordinate|≤3 short-current test.
Exact truncated Gaussian polynomial moments score-free. Nominal estimates, NOT fixed .004 or strict true population."""
from static_projected_current_source_frozen import *
from scipy.special import ndtr
from functools import lru_cache
CUT=3.
def poly(e):
 return [(tuple(int(z)for z in pp),float(c))for pp,c in sy.Poly(sy.expand(e),*x).terms()]
def setup_gate(cam):
 n=ns[cam];k=abs(np.array(n));C=sy.expand(sy.re(sy.prod((z[i]if n[i]>0 else sy.conjugate(z[i]))**int(k[i])for i in range(3))));WV=[]
 for i in range(3):
  w=[sy.S(0)]*6
  for j in (2*i,2*i+1):w[j]=sy.diff(C,x[j])
  WV.append(w)
 for i,j in ((0,1),(0,2),(1,2)):
  w=[sy.S(0)]*6
  for k0 in (2*i,2*i+1):w[k0]=-2*x[k0]*(rr[j]-2*G[j]/5)
  for k0 in (2*j,2*j+1):w[k0]=2*x[k0]*(rr[i]-2*G[i]/5)
  WV.append(w)
 pairs=[(i,j) for i in range(6)for j in range(i,6)]
 grams=[poly(sum(G[k//2]*WV[i][k]*WV[j][k]for k in range(6)))for i,j in pairs]
 return [[poly(e)for e in w]for w in WV],grams,pairs,setup(cam)['ctl']
def get_mom(xx,nmax=8):
 var=np.repeat(G/5,2);sig=var**.5;lo=(-CUT-xx)/sig;hi=(CUT-xx)/sig
 # subtraction tail in positive regime avoids catastrophic cancellation.
 p0=np.where(lo>0,ndtr(-lo)-ndtr(-hi),ndtr(hi)-ndtr(lo))
 p0=np.clip(p0,0,1)
 philo=np.exp(-lo*lo/2)/(2*np.pi)**.5/sig;phihi=np.exp(-hi*hi/2)/(2*np.pi)**.5/sig
 m=[p0,xx*p0+var*(philo-phihi)]
 for n in range(2,nmax+1):
  m.append(xx*m[-1]+(n-1)*var*m[-2]+var*((-CUT)**(n-1)*philo-CUT**(n-1)*phihi))
 return np.array(m),var
def evaluate_gate(M,X,B,cam,pre,op):
 ids,_=pre
 zz=(X[:,ids]/S).reshape(-1,3);bb=(B[:,ids]/S).reshape(-1,3);xx=np.stack([zz.real,zz.imag],axis=-1).reshape(-1,6);bb=np.stack([bb.real,bb.imag],axis=-1).reshape(-1,6)
 mom,var=get_mom(xx)
 @lru_cache(None)
 def prodmom(p):return np.prod(np.stack([mom[n,:,i]for i,n in enumerate(p)],axis=-1),axis=-1)
 def evalpoly(p):return sum((c*prodmom(pw)for pw,c in p),start=np.zeros(len(xx)))
 def diffpoly(p,j):return sum((c*(prodmom(tuple(n+(i==j)for i,n in enumerate(pw)))-xx[:,j]*prodmom(pw))/var[j]for pw,c in p),start=np.zeros(len(xx)))
 WV,grams,pairs,ctl=op
 v=np.stack([np.stack([evalpoly(p)for p in w],axis=-1)for w in WV],axis=1)
 div=np.stack([sum(D[j//2]*diffpoly(w[j],j)for j in range(6))for w in WV],axis=-1)
 raw=np.einsum('nki,ni->nk',v,bb)+div
 c=pack(ctl,xx);L=np.einsum('nki,ni->nk',c[:,:42].reshape(-1,7,6),bb)+c[:,42:]
 g=np.stack([evalpoly(p)for p in grams],axis=-1);Gm=np.zeros((len(xx),6,6))
 for i,(a,b)in enumerate(pairs):Gm[:,a,b]=Gm[:,b,a]=g[:,i]
 mass=prodmom((0,)*6)
 return raw.reshape(len(X),-1,6).mean(1),L.reshape(len(X),-1,7).mean(1),Gm.reshape(len(X),-1,6,6).mean(1),mass.reshape(len(X),-1).mean(1)
def main():
 ops={cam:setup_gate(cam)for cam in CAM};rows=[];source=json.load(open(P/'PROJECTED_CURRENT_SOURCE_DIRECTIONS.json'))['rows']
 for R in (3,4,5):
  M=FieldStrang(R,*PARAM[R],H).model;pre={cam:orbit(M,cam)for cam in CAM};raw=[];hashes=[]
  for seed in SEEDS[R]:
   f=P/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.load(open(P/f'R{R}_static_drift_{seed}_receipt.json'));assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256'];hashes.append(rec['sha256']);d=np.load(f)['snapshots'];levels=[]
   for level in (0,1):
    X=d[level];flat=X.reshape(-1,M.N);part={cam:[]for cam in CAM}
    for j in range(0,len(flat),16):
     Y=flat[j:j+16];b=drift(M,Y)
     for cam in CAM:part[cam].append(evaluate_gate(M,Y,b,cam,pre[cam],ops[cam]))
    levels.append({cam:tuple(np.concatenate([v[k]for v in part[cam]]).reshape(X.shape[:2]+sh).swapaxes(0,1)for k,sh in enumerate(((6,),(7,),(6,6),())))for cam in CAM})
   raw.append(levels)
  for i,seed in enumerate(SEEDS[R]):
   for cam in CAM:
    tr=raw[1-i][1][cam];coe=fit(tr[0],tr[1]);dirs=[]
    for sd in source[cam]['dirs']:
     sl=np.array(sd['ids']);scale=(5/R)**(.5 if cam=='B' and sl[0]==0 else 1.);dirs.append((sl,np.array(sd['w'])*scale))
    for level in (0,1):
     ar=raw[i][level][cam];m,g,indiv,score=evaluate_panel(*ar[:3],coe,dirs)
     jk=np.array([evaluate_panel(*(np.delete(v,k,axis=0)for v in ar[:3]),coe,dirs)[3]for k in range(ar[0].shape[0])]);se=np.sqrt((len(jk)-1)*((jk-jk.mean(0))**2).mean(0))
     r=dict(R=R,seed=seed,camera=cam,level=['coarse','fine'][level],sha256=hashes[i],gate_mass=float(ar[3].mean()),coeff_20_nominal=(20*np.array(score)).tolist(),chain_SE=(20*se).tolist());rows.append(r);print(r,flush=True)
 (P/'STATIC_TYPICAL_GATED_CURRENT.json').write_text(json.dumps(dict(scope='old unordered actual finite-step fields; source frozen weights, cross-root variance controls; original five-frame mean noise, observed |mean|≤3; exact population localized short-gap lower identity, nominal estimate only; not original .004',rows=rows),indent=2)+'\n')
if __name__=='__main__':main()
