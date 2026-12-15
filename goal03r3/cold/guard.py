"""Fresh scalar assembly + directed independent check of the 03R.22 sign.

Usage: python -B guard.py <cold work dir>. Reads only cold fields, no prices.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter
import os,sys,ctypes as ct,tempfile,subprocess,hashlib,json
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np

here=Path(__file__).resolve().parent
RANK=np.array([0,3,8,20,64])
N=180224

def cap_cpus():
    if os.name=='nt':
        if not ct.windll.kernel32.SetProcessAffinityMask(ct.c_void_p(-1),31):
            raise OSError('affinity')
    else:
        os.sched_setaffinity(0,set(sorted(os.sched_getaffinity(0))[:5]))

def compile_guard(temp):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    lib=temp/('outward.dll' if os.name=='nt' else 'outward.so')
    cc=[str(zig),'cc'] if zig.exists() else [os.getenv('CC','cc')]
    cmd=cc+['-O3','-fno-fast-math','-ffp-contract=off','-fPIC','-shared',str(here/'outward.c'),'-o',str(lib),'-lm']
    subprocess.run(cmd,cwd=temp,check=True)
    print('build',*cmd,hashlib.sha256(lib.read_bytes()).hexdigest(),flush=True)
    f=ct.CDLL(str(lib)).guard
    f.argtypes=ct.c_void_p,ct.c_int,ct.c_int,ct.c_int,ct.c_double,ct.c_void_p
    f.restype=None
    def call(S,far,depth,cut=np.inf):
        z=np.ascontiguousarray(S,dtype=np.float64)
        assert z.shape==(len(S),17)
        out=np.empty(len(S))
        f(z.ctypes.data,len(S),int(far),depth,cut,out.ctypes.data)
        assert np.isfinite(out).all() and (out>=0).all()
        return out
    return call

def up(x):return np.nextafter(x,np.inf)
def dn(x):return np.nextafter(x,-np.inf)
def add(x,y):return up(x+y)
def mul(x,y):return up(x*y)
def sq(x):return mul(x,x)
def eighth(x):return sq(sq(sq(x)))
def radical(x,n):
    # The proposed root is only a hint. Check y^n >= x with downward rounding.
    y=up(x**(1/n))
    assert (y>0).all()
    while True:
        z=y
        for _ in range(n-1):
            z=dn(z*y)
        if np.all(z>=x):
            return y
        y=up(y)
def wsum(x,c):
    y=0
    for j,v in enumerate(c):y=add(y,mul(x[:,j],up(v)))
    return y
def fields(X,S,eps=1.01e-6):
    # X columns 3,16,17,18 are lower bounds. Other active columns are upper.
    Y=add(X,up(eps))
    c=dn(X-up(eps))
    e=Y[:,19:28].reshape(-1,3,3)
    W=add(S,up(eps))
    x=radical(wsum(eighth(e[:,:,0]),[.010521,.079245,.155744]),8)
    Dq=add(e[:,:,1],mul(up(.026),e[:,:,0]))
    p=wsum(radical(eighth(Dq),3),[.00105006,.00125120,.00355730])
    D=radical(up(p/dn(.00585856)),8)
    D=mul(D,sq(D))
    # G and H from the joint Gram bound directly.
    C=np.minimum(Y[:,28],W[:,0])
    G=W[:,1]
    H=np.minimum(W[:,2],add(up(.04),mul(up(.469),C)))
    return Y,c,x,D,C,G,H,W[:,3]

def at(data,j):
    Y,c,x,D,C,G,H,gs=data
    t=min(j,48)/8
    # t^l, l<=5 is a small exact dyadic.
    J2=np.maximum(0,Y[:,2])
    J3=Y[:,4]
    J4=Y[:,5]
    J5=up(.0000273)
    def total(x,*xs):
        for y in xs:x=add(x,y)
        return x
    dr=total(*[mul(t**(i-7),Y[:,i]) for i in range(8,13)])
    dn0=add(mul(t,Y[:,14]),mul(t*t,Y[:,15]))
    g=total(Y[:,0],mul(t,np.maximum(2*J2,-c[:,3])),mul(3*t*t,J3),
            mul(4*t**3,J4),mul(5*t**4,J5),mul(up(.05),dr))
    J2=total(J2,mul(3*t,J3),mul(6*t*t,J4),mul(10*t**3,J5))
    J3=total(J3,mul(4*t,J4),mul(10*t*t,J5))
    J4=add(J4,mul(5*t,J5))
    E=sq(add(Y[:,13],dn0))
    n=sq(add(Y[:,6],dn0))
    R=add(Y[:,7],dr)
    Dt=total(D,mul(t,G),mul(t*t/2,H),mul(up(.0202),t**3))
    extra=add(mul(t,H),mul(up(.0606),t*t))
    Gt=add(G,extra)
    Ct=add(C,mul(up(.258),t))
    Xt=add(x,mul(up(.101),t))
    A=np.column_stack((g,J2,J3,J4,E,n,R,Dt,Gt,Ct,Xt,np.full_like(g,t),
                       c[:,16:19],gs,extra))
    assert A.shape==(len(Y),17) and np.isfinite(A).all()
    return A

def rank(data,j,solve,budget,depth):
    # All active columns enter monotonically except the 3 lower floors.
    # The following clustering is merely a scheduling decision.
    A=at(data,j)
    W=A*np.array([2,15,22,30,10,30,2,.7,1,1,.25,0,.6,.6,2,.2,.5])
    def cut(g):
        m=len(g)//2
        u=W[g]
        k=np.ptp(u,axis=0).argmax()
        b=g[np.argpartition(u[:,k],m)]
        return b[:m],b[m:]
    def group(g):
        x=A[g]
        s=x.max(0)
        s[12:15]=x[:,12:15].min(0)
        return s
    groups=[np.arange(len(A))]
    for _ in range(6):
        groups=[s for g in groups for s in cut(g)]
    ceilings=solve(np.stack([group(g) for g in groups]),j==49,depth)
    count=len(groups)
    while count<budget:
        split=[]
        singles=0
        for k in np.argsort(-ceilings):
            if len(groups[k])==1:singles+=1
            else:split.append(k)
            if singles>RANK[-1] or len(split)>=32:break
        if not split:break
        parent=np.repeat(ceilings[split],2)
        children=[s for k in split for s in cut(groups[k])]
        for k in sorted(split,reverse=True):groups.pop(k)
        groups.extend(children)
        trial=solve(np.stack([group(g) for g in children]),j==49,depth)
        ceilings=np.r_[np.delete(ceilings,split),np.minimum(parent,trial)]
        count+=len(children)
    assert np.array_equal(np.sort(np.concatenate(groups)),np.arange(len(A)))
    rows=np.repeat(ceilings,list(map(len,groups)))
    ans=np.sort(rows)[::-1][RANK]
    print('row',j,'groups evaluated',count,'thresholds',ans,flush=True)
    return ans

def run(work):
    cap_cpus()
    stage=work/'goal03r22'
    status=json.loads((work/'complete.json').read_text())
    temp=Path(tempfile.mkdtemp(prefix='guard_',dir=work))
    print('guard directory',temp,'PID',os.getpid(),flush=True)
    solve=compile_guard(temp)
    def read(f):
        file=stage/(f+'.npy')
        assert hashlib.sha256(file.read_bytes()).hexdigest()==status['outputs'][file.name]
        return np.load(file)
    X=read('static')
    S=np.column_stack([read('sharp'),read('high')])
    assert X.shape==(N,29) and S.shape==(N,4)
    start=perf_counter()
    data=fields(X,S)
    A=at(data,0)
    def cap(block):
        y=solve(block,False,7,2.)
        idx=y>.01
        if idx.any():y[idx]=np.minimum(y[idx],solve(block[idx],False,12,2.))
        return y
    order=[49]+list(range(1,49))
    with ThreadPoolExecutor(5) as pool:
        out=[]
        for k,v in enumerate(pool.map(cap,np.array_split(A,352))):
            out.append(v)
            if k%32==0:print('cap blocks',k+1,perf_counter()-start,flush=True)
        y=np.concatenate(out)
        print('cap mean max square',y.mean(),y.max(),np.mean(y*y),flush=True)
        np.save(temp/'guard_cap.npy',y)
        b=np.stack(list(pool.map(lambda j:rank(data,j,solve,1500,9),order)))
    v=b[np.argsort(order)]
    print('total',perf_counter()-start,flush=True)
    np.savez(temp/'guard.npz',cap=y,rank=v)
    if not (here/'guard.npz').exists():
        (here/'guard.npz').write_bytes((temp/'guard.npz').read_bytes())

if __name__=='__main__':
    run(Path(sys.argv[1]).resolve())
