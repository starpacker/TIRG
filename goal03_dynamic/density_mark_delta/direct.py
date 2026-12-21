"""Signed terminal Gram recovery. Default low-memory path keeps three-birth blocks compressed."""
from base import *
import tempfile,ctypes as ct,os,subprocess
from collections import defaultdict,Counter
from itertools import combinations
from math import factorial
from functools import cache
from contextlib import contextmanager
@contextmanager
def library(weighted=False):
    with tempfile.TemporaryDirectory(prefix='tirg-signedmark-')as t:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cmd=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        out=Path(t)/('map.dll'if os.name=='nt'else'map.so')
        src='weighted.c'if weighted else'direct.c'
        subprocess.run(cmd+['-O3','-shared','-fPIC',str(here0/src),'-o',str(out)],cwd=t,check=True)
        api=ct.CDLL(str(out))
        api.run.argtypes=[ct.c_int]*3+[ct.c_void_p]*8+[ct.c_int,ct.c_void_p]+[ct.c_void_p]*(3 if weighted else 0)
        try:yield api.run
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def htable():
    h=np.zeros((5,4,3))
    for a in range(5):
        for c in range(4):
            for idx,y in enumerate((0,2,4)):
                if a<=y:
                    h[a,c,idx]=sqrt(factorial(y)/j.m**y*j.F(y,a)*j.F(y-a+c,c))
    return h
def mat(threshold):
    C=defaultdict(list)
    if threshold>1:
        for (A,B),k in j.vertices().items():
            Q=tuple(i for i in B if i!=61)
            if len(Q)>threshold:continue
            P=tuple(i for i in A if i!=61)
            C[P].append((len(A)-len(P),len(B)-len(Q),len(Q),Q,k))
    if threshold<3:
        for p,rows in j.spectra().items():
            for a,c,d,Q,k in rows:
                if threshold==1 or d>threshold:C[p].append((a,c,d,Q,k))
    keys={};info=[];w=[]
    for p,rows in C.items():
        s=len(info)
        for a,c,d,Q,k in rows:
            t=[a,c,d]+(list(Q)if d<=threshold else[Q])
            info.append(t+[0]*(6-len(t)));w.append(k)
        keys[p]=(s,len(info))
    return keys,np.asarray(info,np.uint8),np.asarray(w),htable()
def shape(D,X,S):
    sym=np.asarray([[e.idx[j.z.image(x)[g]]for x in j.ms]for g in S],np.uint8)
    c=[];rest=[];sp=[]
    for i,v in enumerate(X):
        H=tuple(e.idx[x]for x in v)
        for r in range(min(4,len(H))+1):
            for p in sorted(set(combinations(H,r))):
                if p not in D:continue
                A=list(H);u=1
                for x in p:u*=A.count(x);A.remove(x)
                rest.append([len(A)]+A+[0]*(5-len(A)))
                sp.append((i,*D[p]))
                c.append(sqrt(u)*j.normalize(H))
    return sym,np.asarray(rest,np.uint8),np.asarray(sp,np.int32),np.asarray(c)
def process(api,M,H,X,S,threshold):
    D,I,V,Y=M
    G,R,L,C=shape(D,X,S)
    times=len(H)
    B=np.stack([np.stack([U.get(x,np.zeros((3,10)))for x in X])for key,U in H],axis=2)
    C=np.concatenate((C,B.ravel()))
    T=np.zeros((3,9,8,8,times,10));stat=np.zeros(2,np.int32)
    args=(G,R,I,V,L,C,Y,T)
    assert all(x.flags.c_contiguous for x in args)
    extra=[]
    if threshold==3:
        s=H[0][0][1]
        early=np.asarray([len(s)]+[e.idx[x]for x,r in s],np.uint8)
        ell=np.asarray([sum(y*y for y in x)for x in j.ms],np.uint8)
        diag=np.zeros((4,4,11,times,10))
        extra=[x.ctypes.data for x in (ell,early,diag)]
    ret=api(len(R),times,len(G),*(x.ctypes.data for x in args),threshold,stat.ctypes.data,*extra)
    assert ret==0,ret
    for a in range(8):
        for b in range(a):T[:,:,b,a]=T[:,:,a,b]
    return T,stat,(diag if threshold==3 else None)
def build(space,threshold):
    N=e.Nodes(10)
    D=groups(space)
    M=mat(threshold)
    prices={};counts={}
    path=space/('staticmark_Q'+str(threshold))
    with library(threshold==3)as api,path.open('xb')as f:
        for (i,s),H in D.items():
            X=sorted(set(v for key,G in H for v in G))
            T,stat,L=process(api,M,H,X,j.stab((i,)+s),threshold)
            for k,(key,U)in enumerate(H):
                G=T[:,:,:,:,k]
                f.write(G.astype('<f8').tobytes())
                if threshold==3:f.write(L[:,:,:,k].astype('<f8').tobytes())
                prices[j.shape_name(*key)]=j.cost(N,key,G)
            tag=''.join(j.abc[t]for t in (i,)+s)
            counts[tag]=stat.tolist()
            print(tag,stat,j.account(prices)['total'],flush=True)
    if threshold==1:assert abs(j.account(prices)['total']-j.read('density_mark/joint10.json')['all']['total'])<1.e-7
    summary=account(np.asarray(j.account(prices)['units']))
    print(summary)
    save('order'+str(threshold),dict(prices=prices,counts=counts,summary=summary))
if __name__=='__main__':build(Path(sys.argv[1]),int(sys.argv[2]))
