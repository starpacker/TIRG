"""Retain the purity of every internal contraction in the four-Wick-vertex graph bound."""
from pathlib import Path
import ctypes as ct,os,tempfile,subprocess,sys
from contextlib import contextmanager
from collections import Counter
from fractions import Fraction as F
from math import factorial as fac,prod,comb
from itertools import product
import numpy as np
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_history_center'))
import linear
import center as t
M=t.M
@contextmanager
def tool(source='gram.c'):
    with tempfile.TemporaryDirectory(prefix='history-schmidt-') as td:
        z=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(z),'cc']if z.exists()else[os.getenv('CC','cc')]
        so=Path(td)/('p.dll' if os.name=='nt' else 'p.so')
        subprocess.run(cc+['-fPIC','-O3','-shared',str(base/source),'-o',str(so)],cwd=td,check=True)
        api=ct.CDLL(str(so))
        api.purity.argtypes=[ct.c_int]*3+[ct.c_void_p]*4
        api.purity.restype=ct.c_int
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def native(api,d,r,H,V):
    mom=np.array([1024*i+32*j+k for i,j,k in M.K],dtype=np.int32)
    out=np.zeros((22001,2),dtype=np.uint64)
    h=np.ascontiguousarray(H,dtype=np.uint8)
    v=np.ascontiguousarray(V,dtype=np.uint64)
    assert H.shape==(len(V),d)and len(V)<1<<30 and np.all(v==V)
    assert api.purity(len(H),d,r,h.ctypes.data,v.ctypes.data,mom.ctypes.data,out.ctypes.data)==0
    den=(fac(d)*comb(d,r)*M.ff**2)**2
    return {int(j)-11000:F(int(out[j,0])+(int(out[j,1])<<64),den)for j in np.flatnonzero(out.any(axis=1))}
def kernel(api,c,sign):
    B={};Q={};v={};lo=0
    L=t.layers(c,sign,'all',linear.a(sign))
    for d in reversed(range(7)):
        g=sum((z.get(d,[])for z in L),[])
        H,V,W=M.arrays(g,d)
        B[d],v[d],w=M.masses(d,H,V,W)
        lo+=w
        for r in range(d//2+1):
            p=B[d][r]
            if r<=1:Q[d,r]=p
            else:
                raw=native(api,d,r,H,V)
                assert set(raw)==set(p)
                z={h:min(y,M.ur(raw[h],10**35))for h,y in p.items()}
                assert all(z[h]==z[-h] for h in z)
                Q[d,r]=z
            Q[d,d-r]=Q[d,r]
        del H,V,W
    return B,Q,v,lo
def walk(B,Q):
    inner={}
    for a,b in product(B,repeat=2):
        for j in range(min(a,b)+1):
            inner[a,b,j]=sum(x*Q[b,j].get(p,0)for p,x in Q[a,j].items())
    out=Counter()
    for deg in product(B,repeat=4):
        if sum(deg)%2:continue
        a,b,c,d=deg
        for i in range(min(a,b)+1):
            for j in range(min(a-i,c)+1):
                l=a-i-j
                m=sum(deg)//2-a-d+l
                r,s=b-i-m,c-j-m
                if min(m,r,s)<0:continue
                assert l+r+s==d
                mult=prod(fac(v) for v in deg)//prod(fac(v)for v in(i,j,l,m,r,s))
                y=min(inner[a,b,i]*inner[c,d,s],inner[a,c,j]*inner[b,d,r],inner[a,d,l]*inner[b,c,m])
                out[sum(deg)]+=mult*M.ur(y)
    return sum(out.values())
def cert(api,c,s):
    B,Q,v,lo=kernel(api,c,s)
    fee={str((d,r)):M.out(sum(Q[d,r].values())/sum(B[d][r].values()))for d in B for r in range(2,d//2+1)}
    hi=sum(v.values());v8=walk(B,Q)
    price=2*M.ur(hi+F(t.rate.tail['sigma'])*M.ur(v8-lo**2))
    return dict(purity_ratio=fee,half_squared_fourth_lower=M.out(lo),half_squared_fourth_upper=M.out(hi),
                half_squared_eighth=M.out(v8),norm4_squared=M.out(price),ranks={str(i):M.out(x)for i,x in v.items()})
def run(api,c):
    plus,minus=(cert(api,c,s)for s in (1,-1))
    old=t.json.loads((t.base/'linear.json').read_bytes())[c]
    for tag,v in [('plus',plus),('minus',minus)]:
        assert old[tag]['ranks']==v['ranks']
        assert old[tag]['half_squared_fourth_lower']==v['half_squared_fourth_lower']
        assert F(old[tag]['half_squared_eighth'])>F(v['half_squared_eighth'])
    fee=t.budget(c,plus,minus)
    return dict(plus=plus,minus=minus,**fee)
if __name__=='__main__':
    data={}
    M.m.verify_projection()
    with tool()as api:
        for c in 'AB':
            x=run(api,c)
            data[c]=x
            print(c,x['JS_times_four_rate'],x['KL'],x['norm4sq'],flush=True)
    dst=base/'checked.json'
    if '--write' in sys.argv:
        with dst.open('x',encoding='ascii') as f:t.json.dump(data,f,indent=2);f.write('\n')
    else:assert data==t.json.loads(dst.read_bytes())
