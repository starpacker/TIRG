"""Fixed opposite-sign price. Independent auxiliary Gaussian centers only."""
from pilot import pair2,mid,fx,small,prepare,field,np,Path,sys
from hashlib import sha256
import ctypes as ct,os,tempfile,subprocess,time
here=Path(__file__).resolve().parent
tmp=Path(tempfile.gettempdir())/"tirg_opposed_1218"
seed=1661248356857951099672423
a,b,k,tau,L,T,x0,n=4.,.17,480,1.09,1.37,1.74,.79,80
huber=5.
N=1<<24
chunk=1<<16
batch=512
cap=62
scale=1<<44
def table():
    grid=np.linspace(0,x0,n+1)
    lo=grid[:-1];hi=grid[1:]
    la=1/np.expm1(L)
    aa=1+la
    vv=np.sqrt(1+2*la+la*la*np.cosh(T)**2)-la*np.cosh(T)
    u=((-vv*np.sqrt(lo)+np.sqrt(vv*vv*lo+4*la*aa))/(2*la))**2
    assert np.min(u-hi)>.001
    def fixed(x):return -np.log(u)+2*np.log(aa/(la+vv*np.sqrt(x/u)))+(u-x)*la/aa+x-1
    c0=np.r_[np.inf,-np.log(hi)+hi-1]
    return np.ascontiguousarray(np.column_stack([lo,hi,c0[:-1],c0[1:],fixed(lo),fixed(hi)]))
def cone():
    compiler=Path(tempfile.gettempdir())/"tirg22zig/ziglang/zig.exe"
    com=[str(compiler),"cc"] if compiler.is_file() else [os.environ.get("CC","cc")]
    holder=tempfile.TemporaryDirectory(prefix="tirg_pair_",ignore_cleanup_errors=True)
    path=Path(holder.name)/("pair.dll" if os.name=="nt" else "pair.so")
    subprocess.run([*com,"-O3","-ffp-contract=off","-fno-fast-math","-fPIC","-shared",str(here/"cones.c"),"-o",str(path)],check=True)
    lib=ct.CDLL(str(path));fn=lib.cones
    I,P=ct.c_int,ct.c_void_p
    fn.argtypes=[I,I,P,P,P,P];fn.restype=None
    grid=table()
    f=(fx(1.)-fx(.5))/.75
    params=np.array([a,b,tau,2*np.sqrt(b*np.exp(-.00096*k)),4*fx(.5),f,fx(1.)-f])
    def calc(data):
        rows=np.ascontiguousarray(np.column_stack(data),dtype=np.float64)
        out=np.empty(len(rows),dtype=np.float64)
        fn(len(rows),n,rows.ctypes.data,grid.ctypes.data,params.ctypes.data,out.ctypes.data)
        return out
    return (lib,holder),calc
def prices(data,fn):
    W,A,m,v,o,w,u=data
    eta=np.exp(-.00096*k)
    h=(tau-a*b*b)/A
    global_price=L+fx(1)+abs(v)+.25/h
    far=global_price-.5*A*(1-abs(m))*(tau*huber**2-huber-4*a*b*eta)
    small_price=fn(data)
    large_price=mid(data,h,x0)
    val=W*np.minimum(global_price,np.maximum(np.maximum(small_price,large_price),far))
    assert np.min(val)>=0 and np.isfinite(val).all()
    assert np.min(A)>0 and np.max(abs(m))<.9999
    return val
def row(j,point,fn,formal):
    key=tmp/f"run{j:03d}.npz"
    if formal and key.exists():
        with np.load(key) as fp:
            assert int(fp["j"])==j and int(fp["lower"])<0 and fp["seed"].item()==str(seed)
        return
    tic=time.perf_counter()
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed if formal else 367273817,j])))
    def data():return pair2(point(field(rng,batch)))
    y=np.concatenate([prices(data(),fn) for _ in range(chunk//batch)])
    z=np.minimum(cap,y*(1+1e-6)+1e-8)
    lp=np.log1p(-.95*z/cap)
    assert abs(lp).max()<4
    lower=np.floor((lp-2e-12)*scale).astype(np.int64)
    p,q=np.split(lower,2)
    total=int(p.sum())+int(q.sum())
    assert abs(total)<2**63
    out=dict(j=j,seed=str(seed if formal else 367273817),lower=total,mean=y.mean(),second=(y*y).mean(),mx=y.max(),
             hits=(z>=cap).sum(),sha=sha256(lower.tobytes()).hexdigest())
    if formal:
        path=key.with_suffix(".inprogress.npz")
        np.savez_compressed(path,**out)
        path.replace(key)
    else:
        print("pilot",out)
        d=data()
        delta=np.abs(fn(d)-small(d,a,b,k,tau,L,T,x0,n)[0])
        print("pilot C v NumPy",delta.max())
        assert delta.max()<1e-10
    print("row",j,"sec",round(time.perf_counter()-tic,3),time.strftime("%H:%M:%S"),flush=True)
def merge():
    acc={}
    for j in range(N//chunk):
        with np.load(tmp/f"run{j:03d}.npz") as fp:
            assert fp["j"].item()==j and fp["seed"].item()==str(seed)
            for t in fp.files:acc.setdefault(t,[]).append(fp[t])
    np.savez_compressed(here/"opposite.npz",**acc)
def main():
    cmd=sys.argv[1]
    if cmd=="merge":
        merge()
        return
    p1,point=prepare()
    p2,fn=cone()
    if cmd=="pilot":row(0,point,fn,False)
    elif cmd=="formal":
        tmp.mkdir(exist_ok=True)
        for j in range(N//chunk):row(j,point,fn,True)
        merge()
    else:raise ValueError(cmd)
if __name__=="__main__":main()
