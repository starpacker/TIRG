"""Angular D4 bound on the seventh- and eighth-order branches; retain late V as a spectator."""
from rough import *
from math import comb
from moments import hooks,forces
branches=((7,3),(8,3),(7,2))
@contextmanager
def angular():
    with tempfile.TemporaryDirectory(prefix='tirg-a2ang-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        dest=Path(wd)/('p.dll'if os.name=='nt'else'p.so')
        src=Path(wd)/'a.c'
        kernel=(lc.folder/'moments.h').read_text('utf8').split('static int highborn(')[0]
        src.write_bytes((pairhome/'pure.h').read_text('utf8').replace('#include "angles.h"',kernel).encode())
        subprocess.run(cc+['-O3','-shared','-fPIC',str(src),'-o',str(dest)],cwd=wd,check=True)
        dll=ct.CDLL(str(dest))
        p=ct.c_void_p;j=ct.c_int
        dll.start.argtypes=[p]*4+[j,p]
        dll.process.argtypes=[j,j,p,p]
        dll.finish.restype=None
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def stream(api,E,A):
    z,D=weights2(E,A,f.Nodes(10))
    r=D.shape[1]
    a=int(z['V'][0])if len(z['V'])else -1
    out=np.zeros((3,64,r,r,8))
    codes=(f.ix.astype('i4')@np.array([1,64,4096],'i4')).astype('i4')
    kin=((q-2974)//9000).astype('i4')
    assert not api.start(codes.ctypes.data,kin.ctypes.data,iv.ctypes.data,forces().ctypes.data,r,out.ctypes.data)
    info=json.loads(paths(E)[1].read_bytes())
    h=np.memmap(paths(E)[0],dtype=hdtype,mode='r')
    pos=0
    for j in range(info['parts']):
        data=np.fromfile(base/code(E)/(str(j)+'.raw'),dtype=rawrow)
        word=data['i']>>20
        starts=np.r_[0,np.flatnonzero(word[1:]!=word[:-1])+1]
        P=csr_matrix((data['v'],data['i']%2**20,np.r_[starts,len(word)]),shape=(len(starts),len(D)))
        X=np.ascontiguousarray(P@D)
        end=pos+len(starts)
        assert api.process(len(starts),a,h[pos:end].ctypes.data,X.ctypes.data)==0
        pos=end
    api.finish()
    assert pos==len(h)
    i,j=np.tril_indices(r)
    out[:,:,j,i]=out[:,:,i,j]
    for t,(m,_)in enumerate(branches):
        for j,(a,_)in enumerate(hooks):out[t,:,:,:,j]/=comb(m,a)
    hi=forces().max(axis=0)
    g=np.diagonal(out,axis1=2,axis2=3)
    assert np.all(g<=g[:,:,-1:]*hi[None,None,:,None]*(1+1e-8)+1e-17)
    return out,z['L'][-1],z['labels']
def metric(A,G,L):
    # The unknown split by K of the fresh legs has positive semidefinite energies
    # adding up to G. For any ordered sequence v_j use the centered telescoping form.
    m0=L.shape[1]
    out=np.zeros((3,8,m0))
    parity=sum(sum(v)for v in A)%2
    for t,(m,b)in enumerate(branches):
        T=L[54:117]if m==7 else L[117:]
        assert len(T)==9*m
        for k,M in enumerate(G[t]):
            if not M.any():continue
            y=np.arange(max(1,k),min(9*m,k+9*b)+1)
            y=y[y%2==parity]
            assert len(y)
            U=T[y-1]
            J=M.transpose(2,0,1)
            Z=np.concatenate([U[0:1]+U[-1:],np.diff(U,axis=0)],axis=0)/2
            q2=np.einsum('lti,hij,ltj->hlt',Z,J,Z,optimize=True)
            out[t]+=np.sqrt(np.maximum(q2,0)).sum(axis=1)**2
    return np.sqrt(out)
def angular_rows(api,E,A,folder):
    p=folder/('angles_'+paircode(E,A)+'.npz')
    if not p.exists():
        g,L,labels=stream(api,E,A)
        with p.open('xb')as h:np.savez(h,G=g,L=L,labels=labels)
    with np.load(p)as d:
        ans=metric(A,d['G'],d['L'])
        labels=list(map(str,d['labels']))
    ref=folder/('upper_'+paircode(E,A)+'.npz')
    terms=lc.channels(ref)
    raw=np.zeros_like(ans)
    hi=forces().max(axis=0)
    for (m,h,a,b,mk),y in terms.items():
        if m<7:continue
        assert a==1 and b in (2,3)
        raw[branches.index((m,b))]+=np.sqrt(hi[:,None])*np.linalg.norm(y,axis=0)
    assert np.min(ans[:,-1]-raw[:,-1])>-1.e-9
    return labels,raw,np.minimum(raw,ans)
def process(api,A,folder):
    record={}
    tight=[]
    for E in family(A):
        labels,u,v=angular_rows(api,E,A,folder)
        def norms(a):return a.reshape(3,8,-1,10).sum(axis=2)@f.Nodes(10).w
        record[code(E)]=dict(uniform=norms(u).tolist(),angular=norms(v).tolist())
        tight.append(v)
    rate=np.array(json.loads((pairhome/'rough.json').read_bytes())['matrix'])
    hi=forces().max(axis=0)
    O=np.zeros((11,len(labels)*10))
    for y,(m,b) in zip(sum(tight),branches):
        left=rate[:11,m].copy()
        for j,(r,t)in enumerate(hooks[:-1]):
            n=m-r+t
            c=sqrt(factorial(n)*factorial(m))/factorial(m-r)
            left[n]-=c*sqrt(hi[j])
            O[n]+=c*y[j]
        assert left.min()>-1e-9
        O+=np.maximum(0,left)[:,None]*y[-1]
    rows={s:direct(*key(s),O[:,10*j:10*j+10]**2).tolist()for j,s in enumerate(labels)}
    print(code(A),aggregate(rows,lambda _:True)['total'],file=sys.stderr,flush=True)
    return dict(blocks=record,labels=labels,orders=O.tolist(),rows=rows)
def run2(folder):
    with angular()as api:
        parts={code(A):process(api,A,folder)for A in groups()if len(A)==2}
    return dict(parts=parts,total=aggregate({k:v for m in parts.values()for k,v in m['rows'].items()},lambda _:True))
if __name__=='__main__':print(json.dumps(run2(Path(sys.argv[1])),separators=(',',':')))
