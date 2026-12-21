"""Reconstruct signed low outputs of the high D3 branches."""
from shift import *
from hashlib import sha256
from collections import defaultdict
from itertools import combinations_with_replacement
from budget import gram as rawGram
@contextmanager
def lib():
    with tempfile.TemporaryDirectory(prefix='tirg-pull-')as wd:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        target=Path(wd)/('closed.dll'if os.name=='nt'else'closed.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(stage/'pull.c'),'-o',str(target)],cwd=wd,check=True)
        api=ct.CDLL(str(target))
        api.init.argtypes=[ct.c_int]*2+[ct.c_void_p]*5
        api.pull.argtypes=[ct.c_int]*5+[ct.c_void_p]*5
        api.pull.restype=ct.c_longlong
        try:yield api
        finally:
            api.clear_map()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def gcd4(H):
    c=1.
    for j in range(1,len(H)):c*=1+H[:j].count(H[j])
    return c
def allcoef(P):
    x=tuple(P)
    v=0.
    for i in range(len(x)):
        Q=x[:i]+x[i+1:]
        g=-1. if len(Q)==3 else -.824-.36*z.dot(f.ms[Q[0]],f.ms[Q[1]])
        v+=g*prod(iv[u]for u in Q)
    return v/gcd4(x)
@cache
def twins(z0):
    v=[];c=[]
    lookup={tuple(t):j for j,t in enumerate(f.ms)}
    for J in combinations_with_replacement(range(123),z0-1):
        k=lookup.get(tuple(-f.ix[list(J)].sum(axis=0)))
        if k is None or k<J[-1]:continue
        P=J+(k,)
        v.append(P);c.append(allcoef(P))
    return np.ascontiguousarray(v,np.uint8),np.asarray(c)
def divisor(k,W):
    H=digest(W,5)
    n,lam,w=metrics(W,k)
    # gamma variance of orbit-average divided by covariance = factorial / orbit.
    return w/np.where(H>=0,iv[H],1.).prod(axis=1)
def experiment(api,E,timer):
    ids,U2,U3,d=arrays(E,timer)
    a=d>=4
    k=z0(E)
    H=digest(ids[a],5)
    keys=np.full((len(H),6),255,np.uint8)
    keys[:,0]=d[a]
    for n in [4,5]:keys[d[a]==n,1:n+1]=H[d[a]==n,-n:]
    position=f.ix.astype(np.int32)@np.array([1024,32,1],np.int32)
    wave=U2[a]*divisor(k,ids[a])[:,None]
    g=np.ascontiguousarray(-.824-.36*(f.ix@f.ix.T))
    sym0=sym[list(f.stab((k,)))]
    costs=K.astype(np.int32)
    args=position,costs,keys,sym0,wave
    assert all(x.flags.c_contiguous for x in args)
    code0=api.init(len(H),len(sym0),*(t.ctypes.data for t in args))
    assert code0>0,code0
    print(code(E),'directions',code0,flush=True)
    yc=defaultdict(dict)
    for r,n in [(2,6),(3,6),(3,7)]:
        J=ids[d==r];tt=digest(J,r).astype(np.uint8)
        P,c=twins(n-r)
        v=np.zeros((len(J),64,len(timer.x)))
        argv=tt,P,c,g,v
        assert all(a.flags.c_contiguous for a in argv)
        num=api.pull(len(tt),len(c),r,n-r,len(timer.x),*(a.ctypes.data for a in argv))
        assert num>0,num
        print(code(E),r,n,len(tt),len(c),num,flush=True)
        rate=9000*np.arange(64)+2974*n
        Y=np.zeros((len(J),len(timer.x)))
        for j,t in enumerate(timer.x):
            s=t*timer.quad.u
            L=timer.interp(s)
            Z=np.exp(-(rate[:,None]/z.D)*(t-s))*timer.quad.w*t*f.h
            Y[:,j]=np.einsum('nkl,kl->n',v,Z@L)
        yc[r][n]=Y/divisor(k,J)[:,None]
    api.clear_map()
    return yc
def compare(E,data,T):
    p=np.load(tmp/(code(E)+'_D4.npz'))
    ids,V=p['tag'],p['W']
    n,lam,w=metrics(ids,z0(E))
    N=f.Nodes(10)
    out={}
    for r in sorted(data):
        Y=np.stack([V[n==r],*list(data[r].values())])
        # Integrated temporal Gram, one per d4 signature, no additional angular factors.
        records={}
        for name,t in T.assignment(E).items():
            B=np.einsum('aij,tj->ait',Y,t,optimize=True)
            m=np.einsum('ait,bit,i,t->ab',B,B,w[n==r],N.w,optimize=True)
            records[name]=m.tolist()
        out[str(r)]=records
        s=np.sum(list(records.values()),axis=0)
        print(code(E),r,np.sqrt(np.diag(s)),np.sqrt(s.sum()),flush=True)
    return out
def run():
    T=Time(18);out={}
    with lib()as api:
        for E in selected():
            s=experiment(api,E,T)
            path=tmp/('highlow'+code(E)+'.npz')
            if not path.exists():
                with path.open('xb')as g:np.savez(g,**{str(k)+str(n):v for k,h in s.items()for n,v in h.items()})
            out[code(E)]=compare(E,s,T)
    return out
if __name__=='__main__':
    ans=run()
    p=stage/'signed.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(ans,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for k,t in ans.items():
            for n,a in t.items():
                for h,w in a.items():np.testing.assert_allclose(w,old[k][n][h],rtol=2e-8,atol=1e-9)
