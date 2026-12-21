"""Full Gaussian projection of AA^T outside the zero and six visible modes. Screening only."""
from pilot import *
import os,contextlib,tempfile,ctypes as ct,subprocess,struct,numpy as np
from itertools import combinations_with_replacement
@contextlib.contextmanager
def engine():
    with tempfile.TemporaryDirectory(prefix='tirg-dualcost-')as td:
        fn=Path(td)/('fast.dll' if os.name=='nt'else 'fast.so')
        zig=fn.parent.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'gram.c'),'-o',str(fn)],cwd=td,check=True)
        dll=ct.CDLL(str(fn));i,p=ct.c_int,ct.c_void_p
        dll.pair.argtypes=[i,p,i]+[p]*7
        try:yield dll
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
idx={k:i for i,k in enumerate(q)}
qN=np.array(list(q.values()))
def forward(cam,s,dll,offset=0.):
    obs=[modes[i]for i in ('adc'if cam=='A'else'ade')]
    visible=set(obs+[neg(i)for i in obs])
    mask=bytes(i in visible for i in q)
    def inp(k):
        a={h:t for h,t in defect(k,s).items() if set(h)-visible}
        if offset:a[k,]=offset
        return b''.join(struct.pack('<B3s4xd',len(h),bytes(idx[j]for j in h),float(z)) for h,z in a.items())
    words={i:inp(i) for i in visible}
    table={};T=np.zeros(112)
    for k in obs:
        for l in visible:
            a,b=words[k],words[l]
            r=np.zeros_like(T)
            n=ct.c_int()
            keys=np.zeros(2048,np.uint64);vals=np.zeros(2048)
            count=dll.pair(len(a)//16,a,len(b)//16,b,qN.ctypes.data,mask,r.ctypes.data,ct.byref(n),keys.ctypes.data,vals.ctypes.data)
            assert count>0,count
            T+=2*r
            row={}
            for i in range(n.value):
                z=int(keys[i]);v=[]
                while z!=1:v.append(z%128);z//=128
                row[tuple(sorted(v))]=float(vals[i])
            table[idx[k],idx[l]]=row
    raw=T[:49].reshape((7,7))
    proxy=T[49:98].reshape((7,7))
    zero=T[98:105]
    out=dict(cam=cam,s=s,offset=offset,all=sum(T[:49]),visible=raw[:,0].sum()-sum(zero),keep0=raw[:,0].sum(),
             inverse_with_z=sum(T[105:]),inverse_nonzero=proxy.sum(),
             all_by_n=raw.sum(axis=0).tolist(),cost_by_n=proxy.sum(axis=0).tolist())
    return out,table
if __name__=='__main__':
    data=[]
    with engine()as dll:
        for cam in 'AB':
            for s in (1,-1):
                d,table=forward(cam,s,dll)
                print(d,flush=True);data.append(d)
    if '--store'in sys.argv:
        with (here/'pilot.json').open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
