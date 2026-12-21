"""Compare signed contact coefficients with unreordered old OU outputs."""
from blocks import *
import screen
from account import metrics
import argparse
@contextmanager
def compile_c():
    with tempfile.TemporaryDirectory(prefix='tirg-contact-')as tmp:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else [os.getenv('CC','cc')]
        lib=Path(tmp)/('signed.dll'if os.name=='nt'else'signed.so')
        subprocess.run(cc+['-shared','-fPIC','-O3',str(folder/'signed.c'),'-o',str(lib)],cwd=tmp,check=True)
        api=ct.CDLL(str(lib))
        P,I=ct.c_void_p,ct.c_int
        api.init.argtypes=[P,P,P,I,I]
        api.emit.argtypes=[P,I,P,I,I,I,I]
        api.readback.argtypes=[P]
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def both(E,src,N):
    u=columns(E,src,N,18)
    try:
        screen.MAXRATE=756.
        v=columns(E,src,N,9)
    finally:screen.MAXRATE=588.
    return {k:np.vstack((a[3:-1],v[k][3:-1]))for k,a in u.items()}
def feed(api,E,label,cols):
    root=base/code(E)
    data,note=paths(E)
    doc=json.loads(note.read_bytes())
    assert sha256(data.read_bytes()).hexdigest()==doc['sha256']
    allwords=np.memmap(data,dtype=hdtype,mode='r')
    offset=0
    for j in range(doc['parts']):
        arr=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        words=arr['i']>>20
        starts=np.r_[0,np.flatnonzero(words[1:]!=words[:-1])+1]
        H,units=scaled(E,words[starts],np.ones(len(starts)))
        old=allwords[offset:offset+len(H)]
        assert np.array_equal(H['n'],old['n']) and np.array_equal(H['h'],old['h'])
        offset+=len(H)
        ind=arr['i']%2**20
        ptr=np.r_[starts,len(ind)]
        for l in range(0,len(H),32000):
            stop=min(l+32000,len(H))
            sl=slice(ptr[l],ptr[stop])
            mat=csr_matrix((arr['v'][sl],ind[sl],ptr[l:stop+1]-ptr[l]),shape=(stop-l,next(iter(cols.values())).shape[1]))
            for (i,b,r,mask),C in cols.items():
                if i!=label:continue
                coef=np.ascontiguousarray((mat@C.T)*units[l:stop,None])
                assert coef.shape==(stop-l,27)
                code0=api.emit(H[l:stop].ctypes.data,len(coef),coef.ctypes.data,idx[b[0]],idx[b[1]]if len(b)>1 else -1,
                               idx[r[0]]if r else -1,int(mask))
                assert not code0,code0
    assert offset==len(allwords)
def compare(label,contact,raw):
    s=f.abc[label]
    old=json.loads((here/'signed3.json').read_bytes())[s]
    ref={}
    for h,v in old.items():
        t=tuple(bytes.fromhex(h));w=len(t)
        for j in t:w=w*128+j
        ref[w%(1<<(7*len(t)))+(len(t)<<56)]=v[0]
    ans={}
    for d in range(1,5):
        sel=raw[raw['f0']>>56==d]
        c=contact[contact['f0']>>56==d]
        union=np.union1d(sel['f0'],c['f0'])
        assert len(union)==len(sel)
        if d<=3:assert all(k in union for k in ref if k>>56==d)
        w=union%(1<<56)+sum(1<<(7*j)for j in range(d))
        degree,rate,var=metrics(w,label)
        assert (degree==d).all()
        a=np.zeros((3,len(union)))
        a[0,np.searchsorted(union,sel['f0'])]=sel['f1']
        a[1,np.searchsorted(union,c['f0'])]=c['f2']
        a[2,np.searchsorted(union,c['f0'])]=c['f1']
        def cost(u):return np.linalg.norm(u*np.sqrt(var)).item()
        x,y,z0=a
        piece=dict(n=len(union),nc=len(c),original9=cost(x),contact9=cost(y),contact18=cost(z0),total9=cost(x+y),delta=cost(z0-y))
        if d<=3:
            old0=np.array([ref.get(int(k),0.)for k in union])
            piece.update(old=cost(old0),discrepancy=cost(x-old0),after=cost(x+y-old0),max_weighted=max(abs(x+y-old0)*np.sqrt(var)).item())
            if d==1:piece['signed']=(a[:,0].tolist()+[float(old0[0])])
        ans[d]=piece
    return ans
def signed(dest,save=None):
    N=f.Nodes(10)
    pairs={E:both(E,t,N)for E,t in groups().items()if len(E)>1}
    out={}
    with compile_c()as api:
        for label in dict.fromkeys(f.root):
            s=f.abc[label]
            group=sym[list(f.stab((label,)))]
            assert api.init(mom.ctypes.data,K2.ctypes.data,group.ctypes.data,len(group),idx[label])==0
            for E,data in pairs.items():
                if label not in E:continue
                feed(api,E,label,data)
                print(s,code(E),flush=True)
            table=np.empty(1<<19,dtype='u8,f8,f8')
            n=api.readback(table.ctypes.data)
            assert n>0
            table=table[:n]
            ref=dest/(s+'actual')
            data=np.fromfile(ref,dtype='u8,f8')
            out[s]=dict(sha256=sha256(ref.read_bytes()).hexdigest(),summary=compare(label,table,data))
            if save:
                with (save/(s+'contact')).open('xb')as g:table.tofile(g)
            print(out[s],flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dest',type=Path)
    p.add_argument('--save',type=Path)
    p.add_argument('--write',action='store_true')
    args=p.parse_args()
    out=signed(args.dest,args.save)
    name=folder/'signed.json'
    if args.write:
        with name.open('x',encoding='ascii')as stream:json.dump(out,stream,indent=1);stream.write('\n')
    elif name.exists():
        old=json.loads(name.read_bytes())
        for k,v in out.items():
            assert old[k]['sha256']==v['sha256']
            for d,y in v['summary'].items():
                for t,r in y.items():np.testing.assert_allclose(old[k]['summary'][str(d)][t],r,rtol=5e-7,atol=5e-12)
