"""OU-marked linear to cubic profile; compact projection onto a fixed marker's stabilizer."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_all_pre'))
from close import *
from scipy.sparse import coo_matrix
from numpy.polynomial import legendre
from functools import cache
@contextmanager
def native():
    with tempfile.TemporaryDirectory(prefix='tirg-lags-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'mark.c'),'-o',str(dest)],cwd=wd,check=True)
        dll=ct.CDLL(str(dest))
        dll.mark.argtypes=[ct.c_int]*5+[ct.c_void_p]*9
        try:yield dll.mark
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
emitrow=np.dtype([('id','<u4'),('row','<u4'),('v','<f8')])
def mark_args(E,i,ops):
    rem=list(E);rem.remove(i)
    out=(np.array([idx[k]for k in rem],np.uint8),sym[list(f.stab((i,)))],f.ix.astype(np.int32),iv,*spans_array(rem,ops))
    assert all(t.flags.c_contiguous for t in out)
    return out
def evaluate(api,args,src,band,acc,d):
    a=0;size=0;step=40000
    cap=1200000
    buf=np.empty(cap,emitrow)
    while a<len(src):
        b=min(len(src),a+step)
        n=api(b-a,d,len(args[0]),len(args[1]),cap,*(v.ctypes.data for v in (*args,src[a:b],buf)))
        if n==-1:
            assert step>1
            step//=2
            continue
        assert n>=0,n
        size+=n
        if n:
            vals=buf[:n]
            rows,codes=np.unique(vals['id'],return_inverse=True)
            M=coo_matrix((vals['v'],(codes,vals['row'])),shape=(len(rows),b-a)).tocsr()
            M=M@band[a:b]
            if acc[0] is None:acc[0]=rows,M
            else:
                k,x=acc[0]
                u=np.union1d(k,rows)
                def put(k,A):
                    if len(k)==len(u):return A
                    return coo_matrix((np.ones(len(k)),(np.searchsorted(u,k),np.arange(len(k)))),shape=(len(u),len(k))).tocsr()@A
                acc[0]=u,put(k,x)+put(rows,M)
        a=b
    return size
def collect(api,E,src,ops,N,d,partial=False):
    root=base/code(E)
    _,note=paths(E)
    info=json.loads(note.read_bytes())
    vals=[(c,m,tuple(r))for c,m,r in json.loads((root/'vals.json').read_bytes())]
    T0,nu=assign(E,src,vals,N)
    hs=defaultdict(lambda:[None])
    if partial:
        ids=sorted(set(r for n in range(2,len(E)+1)for r in combinations(E,n)))
        args={}
        for r in ids:
            a=list(E)
            for i in r:a.remove(i)
            args[r]=(np.array([idx[k]for k in a],np.uint8),sym[list(f.stab(r))],f.ix.astype(np.int32),iv,*spans_array(a,ops))
    else:
        ids=sorted(set(E))
        args={i:mark_args(E,i,ops)for i in ids}
    seen=Counter()
    for j in range(info['parts']):
        data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        words=data['i']>>20
        start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
        ind=data['i']%2**20
        w,units=scaled(E,words[start],np.ones(len(start)))
        off=np.r_[start,len(data)]
        h=csr_matrix((data['v'],ind,off),shape=(len(start),len(vals)))
        h=h.multiply(units[:,None]).tocsr()
        del data,words,ind,units,off
        for i in ids:
            seen[i]+=evaluate(api,args[i],w,h,hs[i],d)
    return T0,{i:m[0]for i,m in hs.items()},seen
def split(code):
    mask=code&3
    q=code>>2
    a=[]
    while q:a.append(q%128-1);q>>=7
    return mask,tuple(reversed(a))
@cache
def parse(i,t):
    H=tuple(f.ms[k]for k in t)
    assert z.total(H+(i,))==z.zero
    h,b=f.orbit(H,f.stab((i,)))
    assert h==H
    return len(t),sum(f.q(j)for j in H),sqrt(f.nu(H)/b)
class Rule:
    def __init__(self,N,d):
        self.N=N;self.d=d
        self.rows=[]
        for v in N.u:
            def weights(a,b):
                x=a+(b-a)*N.u
                A=legendre.legvander(2*x-1,N.n-1)@N.inv
                return x,(b-a)*N.w[:,None]*A
            self.rows.append((v,weights(0,v),weights(v,1)))
    @cache
    def integrate(self,p,early,j,mask):
        # Endogenous marker time y=x-l. Integrate x=p+u on two subintervals at u={l}.
        rem=early[:j]+early[j+1:]
        out=np.zeros((4,self.N.n,self.N.n))
        for k in range(4):
            if k>p-early[j][1]:continue
            for a,(v,*pieces)in enumerate(self.rows):
                l=k+v
                for part,(u,wt)in enumerate(pieces):
                    if not part and k==p-early[j][1]:continue
                    x=p+u
                    decay=-sum(f.q(i)*(x-t)for i,t in early)
                    for b,(r,t)in enumerate(rem):
                        if mask>>b&1:decay+=2*f.q(r)*np.minimum(l,x-t)
                    out[k,a]+=f.h*(np.exp(f.h*decay)@wt)
        return out
    def project(self,T0,maps,acc):
        for i,(ids,A)in maps.items():
            keys=[split(int(t))for t in ids]
            labels=sorted(set(t for m,t in keys))
            cols={k:a for a,k in enumerate(labels)}
            global_idx,tot=acc[i]
            for t in labels:
                global_idx.setdefault(t,len(global_idx))
            n=len(global_idx)
            if n>tot.shape[0]:
                tot=np.pad(tot,((0,n-tot.shape[0]),(0,0),(0,0),(0,0)))
            acc[i]=(global_idx,tot)
            choice=np.array([global_idx[t]for t in labels])
            ranks,rates,v=np.array([parse(i,t)for t in labels]).T
            bits={}
            for m in sorted(set(m for m,t in keys)):
                keep=[j for j,(u,t)in enumerate(keys)if u==m]
                bits[m]=(np.array([cols[keys[j][1]]for j in keep]),np.array(keep))
            lags=np.arange(4)[:,None]+self.N.u[None,:]
            damp=v[:,None,None]*np.exp(-f.h*(rates[:,None,None]-f.q(i))*lags)
            for (T,p,early),val in T0.items():
                row=np.zeros((len(labels),4,self.N.n))
                r=A@val.T
                for j,(b,t)in enumerate(early):
                    if i!=b:continue
                    for m,(u,keep)in bits.items():
                        mat=self.integrate(p,early,j,m)
                        row[u]+=np.einsum('ru,klu->rkl',r[keep],mat,optimize=True)
                tot[choice,words[T]]+=row*damp
words={t:j for j,t in enumerate(z.weights())}
def account(N,i,maps):
    names,tot=maps
    deg,lam,w=np.array([parse(i,t)for t in names]).T
    pairs=[(j,words[mirror(t)])for t,j in words.items()if t<mirror(t)]
    lhs,rhs=np.array(pairs).T
    def table(values):
        sq=(values*values).sum(axis=0)
        return float((np.sqrt(sq)@N.w).sum())
    out={}
    for n in sorted(set(deg.astype(int))):
        t=tot[deg==n]
        merged=t.sum(axis=1)
        integral=(merged@N.w).sum(axis=1)
        row=dict(count=len(t),separate=table(t),pairs=table(t[:,lhs]+t[:,rhs]),merged=table(merged),
                 integrated=float(np.linalg.norm(integral)),negative=float(np.linalg.norm(integral/np.sqrt(lam[deg==n]))))
        if n==1:
            assert len(t)==1
            row['signed']=float(integral[0])
            old=json.loads((home/'profile.json').read_bytes())['linear']
            for a,b in [('separate','separate_abs'),('pairs','pair_abs'),('merged','merged_abs'),('signed','pair_signed')]:
                y=old[b][f.root.index(i)]
                assert abs(row[a]-y)<2e-6,(a,y,row[a])
        out[str(n)]=row
    return out
def compute(d=3,select=None):
    N=f.Nodes(10);Q=Rule(N,d)
    acc=defaultdict(lambda:({},np.zeros((0,60,4,N.n))))
    ops=raw()
    with native()as api:
        for E,src in sorted(groups().items(),key=lambda x:-len(x[0])):
            if select and code(E)not in select:continue
            T0,mat,seen=collect(api,E,src,ops,N,d)
            print(code(E),[(code([i]),m.shape,m.nnz,seen[i])for i,(k,m)in mat.items()],flush=True)
            Q.project(T0,mat,acc)
            del T0,mat
    if select:return
    results={}
    for i in f.root:
        r=account(N,i,acc[i])
        results[f.abc[i]]=r
        print(f.abc[i],r)
    dest=here/f'pilot{d}.json'
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(results,g,indent=1);g.write('\n')
    else:
        prev=json.loads(dest.read_bytes())
        for i,y in results.items():
            for k,a in y.items():
                for t,x in a.items():assert abs(x-prev[i][k][t])<max(2e-7,2e-9*abs(x))
if __name__=='__main__':
    compute(d=3,select=[x for x in sys.argv[1:]if not x.startswith('-')])
