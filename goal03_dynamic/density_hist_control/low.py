"""Sparse signed low chaos of |A|^4, using old raw fibers only."""
import sys,ctypes as ct,os,tempfile,subprocess,json
from pathlib import Path
from itertools import product,combinations_with_replacement,permutations
from math import prod,comb,ceil,factorial as fac
from functools import cache
from fractions import Fraction as F
from contextlib import contextmanager
import time
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_history_center'))
import center as t
M=t.M
np=M.np
S=10**9
assert M.fr==S

@contextmanager
def native(source='low.c'):
    with tempfile.TemporaryDirectory(prefix='hc-low-')as td:
        z=Path(td)/'gram'
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=z.with_suffix('.dll'if os.name=='nt'else'.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(base/source),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        lib.solve.argtypes=[ct.c_void_p]*6
        lib.solve.restype=ct.c_int
        try:yield lib
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)

def inputs(cam,s):
    layers=t.layers(cam,s,'all',F(17 if s==1 else 23,40))
    for d in range(7):
        blocks=sum([u.get(d,[])for u in layers],[])
        h=[];z=[];rad=[]
        for r,B,C in blocks:
            H,V=zip(*B);J,W=zip(*C)
            a=np.array(V,dtype=np.int64)[:,None]
            b=np.array(W,dtype=np.int64)[None,:]
            assert (int(np.max(abs(a)))+1)*(1+int(np.max(abs(b))))*r<2**62
            out=np.empty((len(a),b.shape[1],d),np.uint8)
            out[:,:,:len(H[0])]=np.array(H,dtype=np.uint8)[:,None,:]
            out[:,:,len(H[0]):]=122-np.array(J,dtype=np.uint8)[None,:,:]
            h.append(out.reshape(len(a)*b.shape[1],d))
            z.append((r*a*b).ravel())
            rad.append((r*(abs(a)+abs(b)+1)).ravel())
        h=np.concatenate(h);z=np.concatenate(z);rad=np.concatenate(rad)
        h.sort(axis=1)
        k=np.zeros(len(z),dtype=np.int64)
        for i in range(d):k=k*128+h[:,i]
        order=k.argsort();p=np.r_[0,1+np.flatnonzero(np.diff(k[order]))]
        span=int(np.diff(np.r_[p,len(k)]).max())
        if span*(int(np.max(abs(z)))+int(np.max(rad)))+S>=2**63:
            assert sum(abs(int(a))+int(b)for a,b in zip(z,rad))+S<2**63
        y=np.add.reduceat(z[order],p)
        e=np.add.reduceat(rad[order],p)
        v=y//S
        b=(e+y%S+S-1)//S
        assert np.max(abs(v))<500000000 and np.max(b)<1000000
        yield h[order[p]],v.astype(np.int32),b.astype(np.int32)

@cache
def targets():
    maps=[bytes.maketrans(bytes(range(123)),bytes(
        M.idx[tuple(p[j]*k[i[j]] for j in range(3))]for k in M.K))
          for i in permutations(range(3))for p in product((-1,1),repeat=3)]
    index={}
    for n in range(1,5):
        for P in combinations_with_replacement(range(123),n-1):
            rem=tuple(-sum(M.K[i][a]for i in P)for a in range(3))
            if rem not in M.idx or (P and M.idx[rem]<P[-1]):continue
            h=bytes(P+(M.idx[rem],))
            g=min(bytes(sorted(h.translate(m)))for m in maps)
            off=(n-1)*330000+sum(comb(v+i,i+1)for i,v in enumerate(P))
            assert off not in index
            index[off]=g
    assert len(set(index.values()))==847
    return index

def solve(lib,data):
    mom=np.array([1024*i+32*j+k for i,j,k in M.K],np.int32)
    n=np.array([len(x[0])for x in data],np.int32)
    H,V,E=[(ct.c_void_p*7)(*(x[i].ctypes.data for x in data))for i in range(3)]
    out=np.zeros((1320000,4),dtype=np.uint64)
    assert not lib.solve(mom.ctypes.data,n.ctypes.data,H,V,E,out.ctypes.data)
    return out

def fold(raw):
    z={}
    mask=np.ones(len(raw),dtype=bool)
    for i,g in targets().items():
        a,b,c,d=map(int,raw[i])
        v=a+(b<<64)-(1<<128 if b>>63 else 0)
        e=c+(d<<64)
        assert 0<=e<1<<120
        mask[i]=False
        count,x,y=z.get(g,(0,0,0))
        z[g]=count+1,x+v,y+e
    assert not np.any(raw[mask])
    return [[g.hex(),*z[g]]for g in sorted(z,key=lambda g:(len(g),g))]

def masses(terms):
    w=[F()for j in range(5)]
    for h,count,v,e in terms:
        h=bytes.fromhex(h)
        w[len(h)]+=F(16*(abs(v)+e)**2*M.fact(h),count*S**4)
    return w[1:]

def run(lib,cam,s):
    now=time.process_time()
    data=list(inputs(cam,s))
    print(cam,s,'inputs',time.process_time()-now,flush=True)
    table=fold(solve(lib,data))
    print('mass',list(map(float,masses(table))),'total',time.process_time()-now,flush=True)
    return table

if __name__=='__main__':
    with native()as lib:
        for cam in 'AB':
            for s in (1,-1):
                d=run(lib,cam,s)
                file=base/(cam+str(s)+'.json')
                if file.exists():assert d==json.loads(file.read_bytes())
                else:
                    with file.open('x')as f:
                        json.dump(d,f,separators=(',',':'))
                        f.write('\n')
