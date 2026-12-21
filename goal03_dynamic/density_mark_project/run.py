"""Same-time scalar transfer for both extreme gradient splits."""
from pathlib import Path
import sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
loc=Path(__file__).resolve().parent
import struct,hashlib,tempfile,ctypes as ct,subprocess,json,numpy as np
sys.path.insert(0,str(loc.parent/'density_patch'))
import staged_transfer as st
c=st.c
letters={'a':(1,0,0),'d':(-1,-1,0),'c':(1,2,0)}
pair=np.dtype([('tag','u8'),('live','f8'),('full','f8'),('update','f8')])
def digest(path):
    y=hashlib.sha256()
    with path.open('rb')as x:
        while u:=x.read(1<<20):y.update(u)
    return y.hexdigest()
def library(tmp):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
    name=Path(tmp)/('mark.dll'if os.name=='nt'else'mark.so')
    subprocess.run(cc+['-O3','-shared','-fPIC',str(loc/'move.c'),'-o',str(name)],cwd=tmp,check=True)
    api=ct.CDLL(str(name))
    api.init.argtypes=[ct.c_void_p]*3
    assert not api.init(struct.pack('<123i',*c.w),struct.pack('<123i',*c.q),b''.join(t[:123]for t in c.trans))
    return api
def close(api):
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(api._handle)
def read(d):return json.loads((loc.parent/(d+'.json')).read_bytes())
def setup(api):
    p=ct.c_void_p;i=ct.c_int
    api.begin.argtypes=[i]
    api.newmark.argtypes=[i,p,i]
    api.readlow.argtypes=[p]
    api.correct.argtypes=[p,i]
    api.merge.argtypes=[ct.c_char_p,p]
def tag(h):
    a=len(h)<<56
    return a+sum(int(k)<<(7*j)for j,k in enumerate(reversed(h)))
def control(low):
    M=st.Matrix();table={int(k):(a,b)for k,a,b,_ in low}
    H=M.cols
    values=np.array([table.get(tag(h),(0.,0.))for h in H])
    assert sum(tag(h)in table for h in H)==len(table)
    grid=st.grid
    vals=np.zeros(len(H)-1,dtype=pair)
    vals['tag']=[tag(h)for h in H[1:]]
    for k in range(2):
        f0={h:(round(x*grid),)*2 for h,x in zip(H,values[:,k])}
        y=M.solve(f0)
        vals['full' if k else 'live']=[y[h]/grid for h in H[1:]]
    n=len(H)
    tab=np.array([x/c.B for x in M.table])
    mat=st.r.csc_matrix((tab[M.codes],M.inds,M.ptr),shape=(n,n-1))
    out=values+mat@np.column_stack((vals['live'],vals['full']))
    w=np.array([np.sqrt(c.mul(h)*500**len(h)/(c.orbit(h)*st.r.prod(c.q[i]for i in h)))for h in H[1:]])
    delta=np.linalg.norm(w[:,None]*out[1:],axis=0)
    assert np.max(delta)<1e-8
    return vals,dict(before=values[0].tolist(),after=out[0].tolist(),delta=delta.tolist())
def initial(api,art,d,hi):
    assert not api.begin(hi)
    for s0 in 'acd':
        i=c.id0[letters[s0]]
        inp=np.fromfile(loc.parent/'density_insert_contact'/(s0+'old'),dtype='u8,f8,f8')
        x=np.empty(len(inp),dtype='u8,f8');x['f0']=inp['f0'];x['f1']=inp['f1']
        if d>=5:
            path=art/(s0+'actual')
            assert digest(path)==read('density_insert/actual_'+s0)['sha256']
            row=np.fromfile(path,dtype='u8,f8');x=np.r_[x,row[row['f0']>>56==5]]
        sel=x[x['f0']>>56<=d]
        n=api.newmark(i,sel.ctypes.data,len(sel));assert n>0,n
        print(s0,len(sel),n,flush=True)
    if hi==7:return
    a=np.zeros(11593,dtype=pair);m=api.readlow(a.ctypes.data)
    assert 0<m<=len(a)
    return a[:m]
def main(art,high,d=5):
    assert digest(high)==read('density_full_drift/check')['sha256']
    with tempfile.TemporaryDirectory(prefix='tirg-markmove-')as tmp:
        api=library(tmp)
        try:
            setup(api)
            low=initial(api,art,d,5)
            print('low',len(low),flush=True)
            vals,res=control(low)
            print(res,flush=True)
            initial(api,art,d,7)
            n=api.correct(vals.ctypes.data,len(vals));assert n>0
            m=np.zeros((2,3,3))
            seen=api.merge(os.fsencode(high),m.ctypes.data)
            assert seen==n,(seen,n)
            for j in range(2):assert np.isclose(m[j,0,0],read('density_full_drift/check')[str(6+j)]['neg2'][-1])
            return dict(degree=d,low=res,rows=seen,gram=m.tolist())
        finally:close(api)
if __name__=='__main__':
    d=int(sys.argv[3])
    out=main(Path(sys.argv[1]),Path(sys.argv[2]),d)
    print(out)
    file=loc/('move'+str(d)+'.json')
    if '--write'in sys.argv:
        with file.open('x',encoding='ascii')as h:json.dump(out,h,indent=1);h.write('\n')
    else:
        prev=json.loads(file.read_bytes())
        np.testing.assert_allclose(out['gram'],prev['gram'],rtol=1e-8,atol=1e-10)
        np.testing.assert_allclose(out['low']['after'],prev['low']['after'],rtol=1e-8,atol=1e-10)
