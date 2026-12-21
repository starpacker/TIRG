"""Exact white Wick expansion of x=|A|^2 through rank six in the spectral basis."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_six'))
import solve as lib
from math import isqrt,prod
sys.path.insert(0,str(here.parent/'density_hist_extend'))
from data import *
ct=lib.ct
def raw(api,cam,sign,labs,cnt):
    for d,(h,v,e) in enumerate(lib.inputs(cam,sign)):
        assert h.flags.c_contiguous and v.flags.c_contiguous and e.flags.c_contiguous
        assert len(h)<2**31 and np.min(e)>=0 and h.shape==(len(v),d)
        if d==0:
            assert len(v)==1
            yield b'',1,int(v[0]),int(e[0])
        elif d<6:
            a=np.empty_like(h);w=np.empty(len(h),np.uint8)
            api.fold0(d,len(h),h.ctypes.data,a.ctypes.data,w.ctypes.data)
            tally={}
            for u,n,p,z in zip(a,w,v,e):
                x=bytes(u)
                m,s,t=tally.get(x,(int(n),0,0))
                assert m==n
                tally[x]=(m,s+int(p),t+int(z))
            for k,t in tally.items():yield k,*t
        else:
            z=np.zeros((len(cnt),2),np.int64)
            api.fold6(len(h),h.ctypes.data,v.ctypes.data,e.ctypes.data,z.ctypes.data)
            for i in np.flatnonzero(z[:,1]|z[:,0]):
                yield bytes(labs[i]),int(cnt[i]),int(z[i,0]),int(z[i,1])
def create(work):
    words=wordlist(work)
    idx={h:i for i,h in enumerate(words)}
    grid=10**32
    q=[1487+4500*sum(k*k for k in t)for t in lib.M.K]
    g={bytes.fromhex(h):round(v*D)for h,_,v in read('density_adjoint4/g')}
    assert g[b'']==D
    with lib.module(here/'fold.c')as api:
        a,cnt,group=lib.setup(api)
        api.fold6.argtypes=[ct.c_int]+[ct.c_void_p]*4
        api.fold0.argtypes=[ct.c_int]*2+[ct.c_void_p]*3
        api.fold6.restype=api.fold0.restype=None
        for cam,tag in records():
            f=np.zeros((len(words),2),np.int64)
            mid=radius=0
            for h,o,x,e in raw(api,cam,1 if tag=='plus' else -1,a,cnt):
                if len(h)<=4:
                    t=isqrt(grid**2*500**len(h)//prod(q[i]for i in h))
                    mid+=x*g[h]*t
                    radius+=abs(g[h])*(abs(x)+e*(t+1))
                if h:
                    assert 48%o==0 and 0<=e
                    w=(48//o)*lib.M.fact(h)
                    f[idx[h]]=whiten(2*x,2*e,w,lib.S)
                else:
                    lo,hi=(F(read('density_hist_hs/moments')[cam][tag][t])for t in ('second_lower','second'))
                    assert F(2*(x-e),lib.S)<=lo<=hi<=F(2*(x+e),lib.S)
            m,r=(F(2*t,grid*D*lib.S) for t in (mid,radius))
            print(cam,tag,float(m),float(r),np.linalg.norm(f[:,0]/FG),np.linalg.norm(f[:,1]/FG),flush=True)
            yield cam,tag,m,r,f
if __name__=='__main__':
    for cam,tag,m,r,f in create(Path(sys.argv[1])):
        dst=Path(sys.argv[2])/(cam+tag+'.gz')
        data=(str(m)+'\n'+str(r)+'\n').encode()+f.tobytes()
        if dst.exists():assert gzip.decompress(dst.read_bytes())==data
        else:
            with dst.open('xb')as stream:stream.write(gzip.compress(data,mtime=0))
