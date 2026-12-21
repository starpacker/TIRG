"""Use the exact output frequency in a Chebyshev expansion, retaining fresh momentum."""
from screen import *
from contextlib import contextmanager
import subprocess,ctypes as ct
stencil=np.array([1,64,4096],dtype='i4')
mom=(f.ix.astype('i4')@stencil).astype('i4')
K2=(f.ix**2).sum(axis=1).astype('i4')
order=18
@contextmanager
def setup():
    with tempfile.TemporaryDirectory(prefix='tirg-contact-')as tmp:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else [os.getenv('CC','cc')]
        lib=Path(tmp)/('block.dll'if os.name=='nt'else'block.so')
        subprocess.run(cc+['-shared','-fPIC','-O3',str(folder/'block.c'),'-o',str(lib)],cwd=tmp,check=True)
        api=ct.CDLL(str(lib))
        P,I=ct.c_void_p,ct.c_int
        api.init.argtypes=[P,P]
        api.batch.argtypes=[P,I,P,I,I,I,I,I,P,P]
        try:
            assert api.init(mom.ctypes.data,K2.ctypes.data)==0
            yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
@cache
def kernel(B):
    c=np.zeros(2586)
    den=prod(f.q(k)for k in B)
    for n in range(4-len(B)):
        for v in product(f.ms,repeat=n):
            D=tuple(z.neg(b)for b in B)+v
            j=z.total(D)
            if j not in idx:continue
            a=(f.lin if len(D)==1 else -.412-.18*z.dot(*D)if len(D)==2 else -1/6)
            a*=factorial(n+len(B))/factorial(n)/den
            val=a*a*factorial(n)/prod(f.q(k)for k in v)
            if n==0:c[0]+=val
            elif n==1:
                c[1+idx[v[0]]]+=val
                c[124]+=val
            else:
                c[125+19*idx[j]+sum(K2[idx[k]]for k in v)]+=val
                c[2462+idx[v[0]]]+=val
                c[2585]+=val
    confirm=np.array([c[0],c[124],c[2585]])[:4-len(B)]
    np.testing.assert_allclose(np.sqrt(confirm),derivative(B))
    np.testing.assert_allclose(c[1:124].sum(),c[124])
    np.testing.assert_allclose([c[125:2462].sum(),c[2462:2585].sum()],c[2585])
    return c

def batch(api,E,columns0):
    dest,note=paths(E)
    label=code(E)
    meta=json.loads(note.read_bytes())
    assert meta['sha256']==sha256(dest.read_bytes()).hexdigest()
    raw=np.memmap(dest,mode='r',dtype=hdtype)
    offset=0
    price={t:np.zeros((6,8,9))for t in columns0}
    for j in range(meta['parts']):
        data=np.fromfile(base/label/(str(j)+'.raw'),dtype=rawrow)
        words=data['i']>>20
        start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
        ind=data['i']%2**20
        w=raw[offset:offset+len(start)]
        offset+=len(start)
        H=w['h'];n=w['n']
        assert len(w)==len(start) and max(n)+len(E)<=8
        packed=np.zeros(len(w),dtype=np.uint64)
        for u in range(6):packed=np.where(u+1<n,128*packed+1+H[:,u],packed)
        assert np.array_equal(packed,words[start])
        for l in range(0,len(start),24000):
            s=slice(l,l+24000)
            pos=np.r_[start,len(ind)][l:l+24001]
            sub=slice(pos[0],pos[-1])
            matrix=csr_matrix((data['v'][sub],ind[sub],pos-pos[0]),shape=(len(pos)-1,next(iter(columns0.values())).shape[1]))
            positive=matrix.copy();positive.data=abs(positive.data)
            for t,v in columns0.items():
                i,B,r,c=t
                y=np.ascontiguousarray(matrix@v.T)
                y[:,-1]=positive@v[-1]
                assert y.shape==(len(w[s]),order+4)
                r0=idx[r[0]]if r else -1
                p=sum(int(mom[idx[k]])for k in B)
                code0=api.batch(w[s].ctypes.data,len(y),y.ctypes.data,idx[i],p,r0,int(c),
                                3-len(B),kernel(B).ctypes.data,price[t].ctypes.data)
                assert not code0,(code0,label)
    assert offset==len(raw)
    return price
def assess(costs,eps):
    ret=np.zeros((8,9))
    for j,(r,u)in enumerate(((0,0),(1,0),(1,1),(2,0),(2,1),(2,2))):
        for n in range(1,8):
            m=n-r+2*u
            if m<u:
                assert not np.any(costs[j,n])
                continue
            a=comb(m,u)*comb(r,u)*factorial(u)*sqrt(factorial(n)/factorial(m)/factorial(r))
            ret[n]+=a*np.sqrt(costs[j,n])
    ret[:,6:]*=eps
    ret[:,3:6]+=ret[:,6:]
    return ret
def run(select=None):
    N=f.Nodes(10)
    partial={}
    total=defaultdict(lambda:np.zeros((8,9)))
    eps=2*(MAXRATE*.004)**order/factorial(order)
    with setup()as api:
        for E,src in groups().items():
            if len(E)==1 or (select and code(E)not in select):continue
            table=columns(E,src,N,order)
            data=batch(api,E,table)
            for t,cost in data.items():
                i,B,r,m=t
                s=code(E)+'/'+f.abc[i]+'/'+key(m,B,r)
                value=assess(cost,eps)
                total[f.abc[i]]+=value
                partial[s]=output(value)
            print(code(E),{k:np.linalg.norm(v,axis=0)[:6]for k,v in total.items()},flush=True)
    return dict(pilot=True,params=[*reference,'OU','OU_negative','OU_positive','tail','tail_negative','tail_positive'],
                order=order,labels=partial,summary={k:output(v)for k,v in total.items()})
if __name__=='__main__':
    select=[t for t in sys.argv[1:]if not t.startswith('--')]
    result=run(select)
    dest=folder/'block.json'
    if '--write'in sys.argv:
        assert not select
        with dest.open('x',encoding='ascii')as file:json.dump(result,file,indent=1);file.write('\n')
    elif dest.exists()and not select:
        previous=json.loads(dest.read_bytes())
        for k,X in result['summary'].items():np.testing.assert_allclose(X['by_degree'],previous['summary'][k]['by_degree'],rtol=1e-7,atol=1e-12)
