"""Price the 9-node frequency alias against a 23-node transform and an analytic remainder."""
from sample import *
from scipy.fft import dct
from math import comb,factorial as fac
from fractions import Fraction as F
HIGH=23
def coeffs(E,src,N):
    vals=[(i,b,tuple(r))for i,b,r in json.loads((base/code(E)/'vals.json').read_bytes())]
    T,nu=assign(E,src,vals,N)
    cols={}
    ps=np.r_[grid(9)[::-1],grid(HIGH)[::-1],0.]
    for (T0,p,early),y in T.items():
        for j,(i,t)in enumerate(early):
            B=E[:j]+E[j+1:]
            for m in range(1<<len(B)):
                positions=tuple(sorted((k,bool(m>>a&1))for a,k in enumerate(B)))
                k=i,positions
                freq=moment(p,early,j,m,ps,p+N.u)
                if k not in cols:cols[k]=np.zeros((len(ps),len(vals)))
                cols[k][:-1]+=(freq[:-1]*N.w)@y
                cols[k][-1]+=(freq[-1]*N.w)@abs(y)
    pieces=[];keys=[]
    for k,v in cols.items():
        lo=dct(v[:9],type=2,axis=0)/9
        hi=dct(v[9:-1],type=2,axis=0)/HIGH
        hi[:9]-=lo
        hi[0]*=.5
        pieces.append(np.vstack([hi,v[-1]]))
        keys.append(k)
    return keys,np.vstack(pieces)
def normweights(H,n,B):
    qs=np.r_[q/1000.,np.zeros(133)]
    lam=qs[H].sum(axis=1)
    if not B:return lam,n.astype(int)-1
    counts=Counter((idx[b] if born else 122-idx[b],born) for b,born in B)
    target=n.astype(int)-1+sum(1 if y else -1 for _,y in B)
    def multiplier(mode):
        w=np.ones(len(H))
        for (k,born),r in counts.items():
            j=(H==k).sum(axis=1)-int(k==mode)
            for t in range(r):w*=np.maximum(0,j+t+1 if born else j-t)/qs[k]
        return w
    main=multiplier(-1);w=lam*main
    for k in set(k for k,born in counts):
        w+=(H==k).sum(axis=1)*qs[k]*(multiplier(k)-main)
    assert w.min()>-1e-11 and not (w[target<0]>1e-10).any()
    return np.maximum(0,w),target
def norm(E,src,N):
    keys,cs=coeffs(E,src,N)
    kernels=cs.reshape(len(keys),HIGH+1,-1)
    signed=kernels[:,:-1].reshape(len(keys)*HIGH,-1).T
    ab=kernels[:,-1].T
    W=np.zeros((len(keys),7,HIGH+1))
    srcpath,note=paths(E)
    rawfile=np.memmap(srcpath,dtype=hdtype,mode='r')
    start0=0
    for j in range(json.loads(note.read_bytes())['parts']):
        t=np.fromfile(base/code(E)/(str(j)+'.raw'),dtype=rawrow)
        word=t['i']>>20
        start=np.r_[0,np.flatnonzero(word[:-1]!=word[1:])+1]
        A=csr_matrix((t['v'],t['i']%(1<<20),np.r_[start,len(t)]),shape=(len(start),len(signed)))
        words=rawfile[start0:start0+len(start)]
        start0+=len(start)
        for off in range(0,len(words),12000):
            z=slice(off,off+12000)
            val=A[z]
            w=words[z]
            u=(val@signed).reshape(len(w),len(keys),HIGH)
            val.data=abs(val.data)
            g=val@ab
            for j0,(_,B)in enumerate(keys):
                f0,order=normweights(w['h'],w['n'],B)
                for r in set(order):
                    if r>=0:
                        sel=(order==r)
                        W[j0,r,:-1]+=f0[sel]@np.square(u[sel,j0,:])
                        W[j0,r,-1]+=f0[sel]@np.square(g[sel,j0])
    assert start0==len(rawfile)
    return keys,np.sqrt(W)
def convolution(x):
    forces=json.loads((here_insert.parent/'density_pre_exact/transfer.json').read_bytes())
    out=np.zeros((10,HIGH+1))
    for d,c2 in enumerate(forces['force_squared']):
        for r,t in enumerate(x):
            for j in range(min(d,r)+1):
                n=r+d-2*j
                out[n]+=t*(fac(j)*comb(r,j)*comb(d,j)*sqrt(fac(n)*float(F(c2))/fac(d)/fac(r)))
    return out
def run():
    eps=2*3.024**HIGH/fac(HIGH)
    table={k:np.zeros((10,HIGH+1))for k in 'acd'}
    N=f.Nodes(10)
    for E,v in groups().items():
        keys,norm0=norm(E,v,N)
        for (i,B),w in zip(keys,norm0):
            table[f.abc[i]]+=convolution(w)
        print(code(E),flush=True,file=sys.stderr)
    out={}
    for i,t in table.items():
        y=t[:,:-1].sum(axis=1);w=t[:,-1]*eps
        out[i]=dict(orders=(y+w).tolist(),total=np.linalg.norm(y+w),alias=np.linalg.norm(y),tail=np.linalg.norm(w))
    return dict(order=HIGH,error=eps,fields=out)
if __name__=='__main__':print(json.dumps(run(),indent=1))
