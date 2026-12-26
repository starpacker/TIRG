"""Block-rotation Gram maximum-entropy dual optimization with exact replay."""
import numpy as np,sys,json,time
from itertools import product
from scipy.linalg import eigh
from math import lcm
from pathlib import Path
here=Path(__file__).resolve().parent
n=int(sys.argv[1]);C=int(sys.argv[2]);ks=list(range(-n,n+1));ixs=[];mons=[]
def mono(i,j,k,l):
 a=(tuple(sorted((-i,k))),tuple(sorted((-j,l))))
 ab=(tuple(sorted((i,-k))),tuple(sorted((j,-l))))
 return min(a,ab)
for s in range(-2*n,2*n+1):
 ix=[(i,j)for i,j in product(ks,repeat=2)if i+j==s];ixs.append(ix)
 mons.extend([mono(i,j,k,l)for i,j in ix for k,l in ix])
grp={a:i for i,a in enumerate(sorted(set(mons)))};ng=len(grp);A=[];b=np.zeros(ng)
for ix in ixs:
 k=len(ix);F=np.zeros((ng,k,k));G=np.array([[C-i*k0 for k0,l in ix]for i,j in ix])
 for x,(i,j)in enumerate(ix):
  for y,(k0,l)in enumerate(ix):F[grp[mono(i,j,k0,l)],x,y]=1.
 assert np.max(abs(F-F.transpose(0,2,1)))==0
 A.append(F);b+=np.einsum('gij,ij->g',F,G/C)
def evaluate(lam,full=True):
 f=float(lam@b);gg=b.copy();HH=np.zeros((ng,ng));Xs=[]
 for Fx in A:
    M=np.eye(Fx.shape[1])+np.einsum('g,gij->ij',lam,Fx)
    d,U=eigh(M)
    if d.min()<=0:return None
    X=(U*(1/d))@U.T;Xs.append(X);f-=np.log(d).sum()
    if full:
        gg-=np.einsum('gij,ij->g',Fx,X)
        Y=(U*(d**-.5))@U.T
        Q=np.einsum('ij,gjk,kl->gil',Y,Fx,Y).reshape(ng,-1)
        HH+=Q@Q.T
 return f,gg,HH,Xs
lam=np.zeros(ng);start=time.time();best=None
for i in range(1000):
 z=evaluate(lam);f,g,H,X=z
 err=np.max(abs(g));m=min(np.linalg.eigvalsh(x).min()for x in X)
 if i%10==0:print(n,C,i,f,err,m,time.time()-start,flush=True)
 if best is None or err<best[0]:best=(err,[x.copy()for x in X])
 # affine projection in combined symmetric groups; smallest margin is relevant, not residual alone.
 cnt=np.zeros(ng)
 for a in A:cnt+=a.sum(axis=(1,2))
 proj=[x+np.einsum('g,gij->ij',g/cnt,a)for x,a in zip(X,A)]
 ppm=min(np.linalg.eigvalsh(x).min()for x in proj)
 if ppm>1e-8:
    best=(err,proj);print("affine SPD",ppm,flush=True);break
 if err<1e-9:break
 try:p=np.linalg.solve(H+1e-14*np.eye(ng),g)
 except:p=np.linalg.lstsq(H,g,rcond=1e-12)[0]
 gd=g@p
 step=1.
 for j in range(80):
    y=evaluate(lam-step*p,False)
    if y is not None and y[0]<=f-.01*step*gd:break
    step*=.5
 else:break
 lam-=step*p
 if step<1e-16:break
err,X=best
# round, affine correct using exact uncombined monomial groups (same by transposition)
keys=[];vals=[];tar=[]
for ix,x in zip(ixs,X):
 for a,(i,j)in enumerate(ix):
  for b0,(k,l)in enumerate(ix):
   keys.append((tuple(sorted((-i,k))),tuple(sorted((-j,l)))))
   vals.append(C*x[a,b0]);tar.append(C-i*k)
groups={a:i for i,a in enumerate(sorted(set(keys)))};gi=np.array([groups[x]for x in keys]);cnt=np.bincount(gi);gt=np.bincount(gi,weights=tar).astype(np.int64)
S=10**10;d=lcm(*[int(c)for c in np.unique(cnt)]);D=S*d
V=np.rint(np.array(vals)*S).astype(np.int64);gs=np.array([sum(int(x)for x in V[gi==g])for g in range(len(cnt))],dtype=object)
I=[int(d*int(x)+(int(gt[g])*D-d*gs[g])//int(cnt[g]))for x,g in zip(V,gi)]
assert all(sum(I[i]for i in np.flatnonzero(gi==g))==int(gt[g])*D for g in range(len(cnt)))
out=[];off=0;positive=0
for ix in ixs:
 k=len(ix);M=[I[off+i*k:off+(i+1)*k]for i in range(k)];off+=k*k
 assert all(M[i][j]==M[j][i]for i in range(k)for j in range(k))
 a=[r.copy()for r in M];d0=1
 for j in range(k):
    if a[j][j]<=0:print('FAIL exact Gram',err,'margin',m,flush=True);sys.exit(1)
    positive+=1
    for i in range(j+1,k):
       for l in range(j+1,k):
          z=a[i][l]*a[j][j]-a[i][j]*a[j][l];assert z%d0==0;a[i][l]=z//d0
    d0=a[j][j]
 out.append(dict(s=sum(ix[0]),indices=ix,matrix=M))
ret=dict(degree=n,Ctheta2=C,denominator=D,blocks=out,positive_pivots=positive,coefficient_identities=len(cnt),numeric_error=err)
(here/f'bernstein_dual_scaled_{n}_{C}.json').write_text(json.dumps(ret,separators=(',',':'))+'\n')
print('CERTIFIED',n,C,positive,len(cnt),time.time()-start,flush=True)
