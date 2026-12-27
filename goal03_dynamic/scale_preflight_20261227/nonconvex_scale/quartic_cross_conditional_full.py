"""Full 427 mixed-cross conditional Poisson polynomial, shared time-pattern groups.
Floating auxiliary Gaussian comparison, actual physical residual not certified."""
from quartic_second_skew_conditional import *
from itertools import permutations,product
from fixed_witness_wick_resolvent import raw_wick
from scipy.sparse import save_npz,load_npz
class FullCross:
    def __init__(self,build_now=False):
        here=Path(__file__).resolve().parent
        if not build_now and (here/'quartic_cross_poisson_matrix.npz').exists():
            x=np.load(here/'quartic_cross_poisson_words.npz');self.ws=[tuple(int(k)for k in w[:n])for w,n in zip(x['words'],x['rank'])];self.const=x['const'];self.P=load_npz(here/'quartic_cross_poisson_matrix.npz')
        else:self.build()
        self.group=[(k,np.array([w for w in self.ws if len(w)==k],int).reshape(-1,k))for k in [2,4,6]]
        transforms=[(p,s)for p in permutations(range(3))for s in product([-1,1],repeat=3)]
        self.rot=np.array([[M.idx[tuple(k)]for k in np.asarray(M.keys)[:,p]*s]for p,s in transforms])
    def build(self):
        t=time.time();D=tasks();OP=Operator();n=427;P={};const=np.zeros(n)
        for g,(seq,pat) in enumerate(D.items()):
            gaps=list(pat);cols=sorted(set(j for x in pat.values()for j in x));ci={k:i for i,k in enumerate(cols)}
            weights=np.zeros((len(gaps),len(cols)))
            for i,gg in enumerate(gaps):
                for j,a in pat[gg].items():weights[i,ci[j]]=a
            W=OP.batch(seq,gaps);ww=list(W)
            vals=np.stack([W[w]for w in ww])@weights
            for w,v in zip(ww,vals):
                if not np.any(abs(v)>1e-24):continue
                if not w:const[cols]+=v;continue
                v=v/sum(q[k]for k in w)
                for u,c in raw_wick(w).items():
                    if not u:continue
                    if u not in P:P[u]=np.zeros(n)
                    P[u][cols]+=c*v
            if g%10==0:print('group',g+1,len(D),'words',len(P),'elapsed',time.time()-t,flush=True)
        self.ws=sorted(P,key=lambda w:(len(w),w));I=[];J=[];V=[]
        for j,w in enumerate(self.ws):
            a=P[w];nz=np.flatnonzero(abs(a)>1e-24);I.extend([j]*len(nz));J.extend(nz);V.extend(a[nz])
        self.P=csr_matrix((V,(I,J)),shape=(len(self.ws),n));self.const=const
        here=Path(__file__).resolve().parent;save_npz(here/'quartic_cross_poisson_matrix.npz',self.P,compressed=True);np.savez_compressed(here/'quartic_cross_poisson_words.npz',words=np.array([list(w)+[-1]*(6-len(w))for w in self.ws],dtype=np.int16),rank=np.array(list(map(len,self.ws))),const=const)
        out=dict(scope='actual-camera shared Gaussian mixed symmetric-skew cross conditional Poisson polynomial; auxiliary control only',nwords=len(self.ws),nonzero=self.P.nnz,rank_counts=dict(Counter(map(len,self.ws))),constant_norm=float(np.linalg.norm(const)),elapsed=time.time()-t)
        (here/'quartic_cross_conditional_full.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
    def eval(self,X,C,orient):
        ix0=self.rot[orient];Y=X[:,ix0];A=C[:,ix0];v=np.zeros((len(X),427));off=0
        for k,ix in self.group:
            for j in range(0,len(ix),256):
                z=ix[j:j+256];F=Y[:,z];ga=np.zeros(F.shape[:2],complex)
                for l in range(k):
                    jj=[h for h in range(k)if h!=l];p=np.prod(F[:,:,jj],axis=-1)
                    ga+=A[:,z[:,l]]*p
                v+=(ga@self.P[off+j:off+j+len(z)]).real
            off+=len(ix)
        return v+self.const
if __name__=='__main__':FullCross(True)
