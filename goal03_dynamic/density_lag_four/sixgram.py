"""Squared norm of D4's cubic creation on rank four via two three-leg partitions."""
from scale import *
origin=16384
u=f.ix.astype(np.int32)@np.array([1024,32,1],np.int32)
def wave(E):return -sum(int(u[idx[i]])for i in E)
@cache
def shells(iv0):
    s=np.asarray(iv0)
    G=np.zeros((4,2*origin))
    G[0,origin]=1.
    for j in range(1,4):
        for k,x in zip(u,s):G[j]+=x*np.roll(G[j-1],k)
    return G
class Splits:
    def __init__(self,E,H):
        g=sym[list(f.stab(E))]
        p=wave(E)
        self.p=p
        n=len(H);self.n=n
        J=np.array(H,np.uint8)
        assert J.shape==(n,4)
        images=np.sort(g[:,J].reshape(-1,4),axis=1)
        assert (u[images].sum(axis=1)==p).all()
        T,offset,cnt=np.unique(images,axis=0,return_index=True,return_counts=True)
        assert (len(g)%cnt==0).all()
        out=[]
        for j in range(4):
            sel=np.flatnonzero(T[:,j]!=T[:,j-1]) if j else np.arange(len(T))
            k=T[sel,j]
            mult=cnt[sel]*(T[sel]==k[:,None]).sum(axis=1)/len(g)
            out.append((np.delete(T[sel],j,axis=1),k,mult,offset[sel]%n))
        self.R,self.k,self.c,self.src=(np.concatenate(r)for r in zip(*out))
        R=self.R
        self.perm=np.where(R[:,0]==R[:,2],1,np.where((R[:,0]==R[:,1])|(R[:,1]==R[:,2]),3,6))
        # One row per shared X and missing momentum k. The table of other
        # k' with the same X is only used for the quadratic form below.
        self.parts={}
        for n in (1,2):
            X=[];Y=[];mass=[];order=[]
            for j in range(3):
                a=R[:,j:j+1]
                b=np.delete(R,j,axis=1)
                A,B=(a,b)if n==1 else (b,a)
                perm=1 if n==1 else (1+(A[:,0]!=A[:,1]))
                X.append(A);Y.append(B);mass.append(self.c/(3*perm));order.append(self.src)
            X,Y,mass,order=(np.concatenate(v)for v in (X,Y,mass,order))
            tag=np.concatenate([X,np.tile(self.k,3)[:,None]],axis=1)
            U,loc=np.unique(tag,axis=0,return_inverse=True)
            self.parts[n]=(U[:,:n],U[:,n],loc,Y,mass,order)
    def pair(self,n,s,C,V):
        X,k,row,Y,mass,col=self.parts[n]
        z=mass*np.prod(s[Y],axis=1)
        A=coo_matrix((z,(row,col)),shape=(len(k),self.n)).tocsr()
        # Only the j=1,2 intersections need a matrix. Group by X.
        perm=1 if n==1 else 1+(X[:,0]!=X[:,1])
        scalar=9*perm*np.prod(s[X],axis=1)
        offsets=np.r_[0,np.flatnonzero((X[1:]!=X[:-1]).any(axis=1))+1,len(X)]
        out=np.zeros(V.shape[1])
        for i in range(0,len(offsets)-1,140):
            idx=offsets[i:i+141];a=idx[0];b=idx[-1]
            count=np.diff(idx)
            size=int((count*count).sum())
            rr=np.repeat(np.arange(a,b),np.repeat(count,count))
            pos=np.cumsum(count*count)-count*count
            cc=(np.arange(size)-np.repeat(pos,count*count))%np.repeat(count,count*count)+np.repeat(idx[:-1],count*count)
            freq=u[k[rr]]+u[k[cc]]+u[X[rr]].sum(axis=1)-self.p
            assert np.max(abs(freq))<origin
            values=C[n,origin+freq]*scalar[rr]
            Q=coo_matrix((values,(rr-a,cc-a)),shape=(b-a,b-a)).tocsr()
            Q.eliminate_zeros()
            Z=A[a:b]@V
            out+=np.einsum('ij,ij->j',Z,Q@Z)
        return out
    def gram(self,V,s=iv):
        C=shells(tuple(s))
        sR=np.prod(s[self.R],axis=1)
        T=coo_matrix((sR*self.c,(self.k,self.src)),shape=(123,self.n)).tocsr()@V
        P=(u[:,None]+u[None,:]==self.p)
        A=np.einsum('ij,ij->j',T,P@T)
        B=self.pair(1,s,C,V)
        D=self.pair(2,s,C,V)
        weight=self.c**2*sR*C[3,origin+u[self.k]]/self.perm
        W=np.bincount(self.src,weights=weight,minlength=self.n)
        J=np.einsum('i,ij,ij->j',W,V,V)
        ans=A+B+D+J
        assert min(ans)>-1e-8
        return ans,np.stack([A,B,D,J])
def check():
    # Compare to a fully emitted production on three deterministic inputs.
    path=top/'corners.json'
    if '--extract'in sys.argv:
        samples={}
        for E,l in consume():
            if code(E)not in {'a','d','ddc'}:continue
            H,T=kernels(E,l)
            U=next(iter(T.values()))
            ids=np.arange(0,len(H),max(1,len(H)//32))[:32]
            V=U[ids,:].copy();V/=np.linalg.norm(V)+1e-30
            samples[code(E)]=dict(H=[H[k]for k in ids],V=V.tolist())
        with path.open('x',encoding='ascii')as g:json.dump(samples,g,separators=(',',':'));g.write('\n')
    samples=json.loads(path.read_bytes())
    ops=raw();tab=spans_array((),ops)
    with native()as api:
        for tag,row in samples.items():
            E=tuple(f.root['acd'.index(i)] for i in tag)
            H=list(map(tuple,row['H']));V=np.array(row['V'])
            S=Splits(E,H)
            rows,M=prop(api,tab,H,E[0],False,E[1:])
            n,r,w=metrics(rows,E[0],E[1:])
            sel=n==6
            for b in (1.,2.):
                s=iv.copy()
                for k in E:s[[idx[k],122-idx[k]]]=iv[[idx[k],122-idx[k]]]*b
                val,parts=S.gram(V,s)
                mass=np.prod((s/iv)[digest(rows[sel],6)],axis=1)
                test=(w[sel]*mass)@(M[sel]@V)**2
                err=np.max(abs(val-test))/(np.max(abs(test))+1e-40)
                print(code(E),len(H),b,err,flush=True)
                assert err<1e-10
if __name__=='__main__':check()
