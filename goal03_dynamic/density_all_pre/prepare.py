"""Compiled index for the pre-third-insertion Wick map, all degrees together."""
from pathlib import Path
from collections import Counter,defaultdict
from contextlib import contextmanager
from itertools import combinations
from math import prod,factorial,sqrt
from scipy.sparse import coo_matrix
import os,sys,json,subprocess,ctypes as ct,tempfile
import numpy as np
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_mark'))
import fock as f
z=f.z
idx={v:i for i,v in enumerate(f.ms)}
q=np.asarray([z.q(v) for v in f.ms],np.int32)
sym=np.array([[idx[z.image(i)[g]]for i in f.ms]for g in range(48)],np.uint8)
K=np.asarray([(v-2974)//9000 for v in q],np.uint8)
iv=1000./q
def canon(v):return tuple(sorted(v))
def code(v):return ''.join(f.abc[t]for t in v)
def groups():
    E=defaultdict(list)
    for g,words in z.partitions(2).items():
        v=canon(i for i,l in next(iter(words))[1])
        E[v].append(g)
    return E
def raw():
    T=defaultdict(list)
    for (A,B),v in f.vertices().items():
        amp=v*sqrt(prod(int(q[i])/1000 for i in B)/prod(int(q[i])/1000 for i in A))
        amp*=prod(factorial(n)for n in Counter(A).values())
        r=sum(int(q[i])for i in B)-sum(int(q[i])for i in A)
        T[A].append((B,r,amp))
    rates=sorted({r for rows in T.values() for B,r,w in rows})
    assert len(rates)<=128
    num={v:i for i,v in enumerate(rates)}
    span={};states=[];coef=[]
    for P,rows in T.items():
        u=len(states)
        for B,r,v in rows:
            states.append([len(B),*B]+[0]*(3-len(B))+[num[r]])
            coef.append(v)
        span[P]=u,len(states)
    return np.asarray(states,np.uint8),np.asarray(coef),rates,span
def operands(H):
    for n in range(1,min(4,len(H))+1):
        for P,b in Counter(combinations(H,n)).items():
            u=list(H)
            for x in P:u.remove(x)
            yield P,tuple(u),b
def multiply(x,v,mask=0):
    if not v:
        yield x,mask,1.
        return
    i=v[0]
    for y,r,w in multiply(x+(i,),v[1:]):
        yield y,mask|(r<<1),w
    if 122-i in x:
        g=list(x);g.remove(122-i)
        for y,r,w in multiply(tuple(g),v[1:]):
            yield y,mask|(1+r*2),w*x.count(122-i)*iv[i]
def generate(src,ops):
    B,A,rates,span=ops
    left=[];coeff=[];sp=[]
    for c,g in enumerate(src):
        v,d,h=(tuple(idx[x]for x in t)for t in g)
        a=Counter()
        for P,R,b in operands(v):
            for t in range(*span.get(P,(0,0))):
                Q=tuple(map(int,B[t,1:1+B[t,0]]))
                r=int(B[t,-1])
                for H,ms,u in multiply(R+Q,d):
                    a[canon(H),ms,r]+=A[t]*u*b
        for (H,ms,r),w in a.items():
            for P,R,k in operands(H):
                if P not in span:continue
                assert len(R)<=4
                left.append([len(R),*R]+[0]*(5-len(R))+[len(h),*h]+[0]*(2-len(h))+[len(d)])
                coeff.append(w*k)
                sp.append([*span[P],((c*4+ms)*128+r)*128])
    return np.asarray(left,np.uint8),np.asarray(coeff),np.asarray(sp,np.int32)
@contextmanager
def compiled():
    with tempfile.TemporaryDirectory(prefix='tirg-prethird-')as work:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=Path(work)/('maps.dll'if os.name=='nt'else'maps.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(home/'maps.c'),'-o',str(lib)],cwd=work,check=True)
        api=ct.CDLL(str(lib))
        api.build.argtypes=[ct.c_int]*2+[ct.c_void_p]*8+[ct.c_int]*3+[ct.c_void_p]
        api.compress.argtypes=[ct.c_int,ct.c_void_p,ct.c_int]+[ct.c_void_p]*3
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def calculate(api,E,src,ops,project=None,record=None):
    B,A,rates,span=ops
    left,coef,sp=generate(src,ops)
    count=int((sp[:,1]-sp[:,0]).sum())
    group=np.ascontiguousarray(sym[list(f.stab(E))],np.uint8)
    args=(group,K,iv,sp,left,coef,B,A)
    assert all(x.flags.c_contiguous for x in args)
    nb=max(1,(count//1200000)|1)
    print('start',code(E),len(sp),count,nb,flush=True)
    hist=np.zeros(8,np.int64)
    table={};links=0
    row=[];col=[];val=[]
    adj=np.zeros(2**20)
    for b in range(nb):
        data=np.empty(min(7000000,count*4),dtype=[('i','<u8'),('v','<f8')])
        n=api.build(len(sp),len(group),*(v.ctypes.data for v in args),b,nb,len(data),data.ctypes.data)
        assert n>=0,n
        links+=n
        if n==0:
            del data
            continue
        c=np.unique(data[:n]['i']%2**20)
        ix=np.full(2**20,-1,np.int32)
        glob=np.array([table.setdefault(t,len(table))for t in map(int,c)])
        ix[c]=np.arange(len(c))
        gram=np.zeros((len(c),len(c)))
        assert api.compress(n,data.ctypes.data,len(c),ix.ctypes.data,gram.ctypes.data,hist.ctypes.data)==0
        rr,cc=np.nonzero(gram)
        row.append(glob[rr]);col.append(glob[cc]);val.append(gram[rr,cc])
        del gram
        if record is not None:record(data[:n],glob,ix)
        if project is not None:
            keys,wt=project
            # Keys in the file are in ascending order. Search only one jump per distinct word.
            words=data[:n]['i']>>20
            off=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1,n]
            loc=np.searchsorted(keys,words[off[:-1]])
            flag=np.flatnonzero(keys[loc]==words[off[:-1]])
            rep=np.diff(off)[flag]
            ind=np.repeat(off[flag]-np.cumsum(rep)+rep,rep)+np.arange(rep.sum())
            sel=ix[data['i'][ind]%2**20]
            adj[glob]+=np.bincount(sel,weights=np.repeat(wt[loc[flag]],rep)*data['v'][ind],minlength=len(c))
            del words,loc,sel,ind,rep,flag,off
        del data
    vals=[(u//2**16,u//2**14%4,(rates[u//128%128],rates[u%128]))for u in table]
    M=coo_matrix((np.concatenate(val),(np.concatenate(row),np.concatenate(col))),shape=(len(table),)*2).tocsr()
    print('pre',code(E),links,len(table),hist,flush=True)
    return vals,M,dict(columns=len(table),words=hist.tolist(),links=links),adj[:len(table)]
if __name__=='__main__':
    with compiled()as api:
        src=raw()
        for key,v in groups().items():
            if code(key)in sys.argv:calculate(api,key,v,src)
