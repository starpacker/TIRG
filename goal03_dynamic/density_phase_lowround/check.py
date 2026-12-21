"""One-to-six certificate for the c trial, read as exact binary64 coefficients."""
import sys,os,json,ctypes as ct
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_phase_audit'))
from expand import *
sys.path.insert(0,str(source))
import graph as graph
from hashlib import sha256
from math import isqrt
def enc(z):return z.to_bytes(16,'little',signed=True)
def view(B,j):
    i=32*j
    return tuple(int.from_bytes(B[k:k+16],'little',signed=True)for k in (i,i+16))
scale=1<<55
def xball(f):
    p,q=float(f).as_integer_ratio()
    z,r=divmod(p*scale,q)
    if 2*r>q:z+=1
    return enc(z)+enc(int(r!=0))
def text(a,d=21,lower=False):
    v=a*10**d
    x=int(v//1 if lower else -((-v)//1))
    return ('-'if x<0 else '')+str(abs(x)//10**d)+'.'+str(abs(x)%10**d).zfill(d)
def rt(a):
    t=10**24
    r=isqrt(int(a*t*t))
    return F(r+(r*r<a*t*t),t)
def activate(api,X):
    P=ct.c_void_p
    z=graph.st.Matrix()
    first=z.cols[1:]
    data=b''.join(h.ljust(7,b'\0')+bytes([len(h)])for h in first)
    n=api.setup(len(first),data,0.,0.)
    assert n==len(X)==177558
    cnt=np.zeros((7,7),'i4')
    sizes=np.zeros(n,'i4')
    low=np.empty((n-len(first),8),'u1')
    scratch=[np.empty(n,'d')for _ in range(3)]
    assert api.dump(low.ctypes.data,*(v.ctypes.data for v in scratch))==len(first)
    H=first+[bytes(x[:6])for x in low]
    assert len(set(H))==n
    balls=b''.join(map(xball,X))
    out=ct.create_string_buffer((n+1)*32)
    api.certified.argtypes=[P,P,P,ct.c_int64,ct.c_int64,P,P]
    nctx=api.certified(balls,out,data,round(bias*2**60),round(linear*2**60),
                       cnt.ctypes.data,sizes.ctypes.data)
    assert nctx>0
    return H,sizes.tolist(),out.raw,cnt.tolist(),nctx
def exact_low(X,H,B):
    # No rank-six input can reach rank zero or one. Re-evaluate both rows
    # using the archived, unrounded rank-five integer columns as a cross check.
    M=graph.st.Matrix()
    assert H[:len(M.cols)-1]==M.cols[1:]and H[0]==bytes([Z])
    for t,row in [(0,len(X)),(1,0)]:
        pos=np.flatnonzero(M.inds==t)
        columns=np.searchsorted(M.ptr[1:],pos,side='right')
        target=sum(F.from_float(float(X[j]))*M.table[M.codes[i]]
                   for i,j in zip(pos,columns))/graph.c.B
        z,r=view(B,row)
        assert abs(target*scale-z)<=r
def residual(X,additional=None):
    assert graph.c.S.bias==bias and graph.c.S.lin==linear
    assert list(graph.c.q)==[int(500*q)for q in Q]
    assert list(graph.c.w)==[i+64*j+4096*k for i,j,k in V]
    assert all(graph.c.id0[k]==i for i,k in enumerate(V))
    assert set(t[:123]for t in graph.c.trans)==set(t[:123]for t in G)
    phase=list(intrinsic())[1]
    E0=graph.endpoint(1);A0=graph.c.column(graph.c.canon(graph.I))
    f=graph.c.q[graph.I[1]];r=graph.c.rate(graph.I)
    for h in set(phase)|set(A0)|set(E0):
        assert phase.get(h,0)==F(10**6*(E0.get(h,0)*r-f*A0.get(h,0)),graph.c.B*r)
    if additional is not None:
        for h,v in additional.items():phase[h]=phase.get(h,F())+v
    old=graph.project
    try:
        graph.project=base
        with graph.library('integer')as api:
            H,sizes,B,C,nctx=activate(api,X)
    finally:
        graph.project=old
    exact_low(X,H,B)
    bs=json.loads((here/'counts.json').read_bytes())
    assert all(sum(len(h)==n for h in H)==bs['orbit'][n]for n in range(1,7))
    assert all(sum(o for o,h in zip(sizes,H)if len(h)==n)==bs['oriented'][n]for n in range(1,7))
    assert set(phase)<=set(H)|{b''}
    z,r0=view(B,len(H))
    assert r0>=0
    k=phase.get(b'',F())
    lo=F(z-r0,scale)+k;hi=F(z+r0,scale)+k
    vals=Counter()
    group=Counter()
    hiRad=Counter()
    for j,h in enumerate(H):
        z,r=view(B,j)
        assert r>=0
        d=len(h)
        hiRad[d]=max(hiRad[d],r)
        energy=tuple(sorted(E[i]for i in h))
        multi=prod(fac(m) for m in Counter(h).values())
        orbit=sizes[j]
        if h in phase:
            a=phase[h]*scale+z
            z=-((-abs(a))//1)
        group[energy,orbit]+=multi*(abs(z)+r)**2
    for (energy,orbit),a in group.items():
        q=[F('2.974')+9*t for t in energy]
        vals[len(energy)]+=F(a,orbit*scale**2)/(prod(q)*sum(q))
    value=rt(sum(vals.values()))
    assert value<F('1e-3')and hi-lo<F('1e-3')
    return dict(solution_sha256=sha256(X.tobytes()).hexdigest(),coefficient_grid=scale,
                graph_counts=C,exchange_blocks=nctx,
                center=[text(lo,lower=True),text(hi)],center_radius=text(F(r0,scale)),
                rank_max_radius={str(i):text(F(hiRad[i],scale))for i in range(1,7)},
                rank_negative={str(i):text(rt(vals[i]))for i in range(1,7)},
                negative=text(value))
def check(path):
    with np.load(path/'solution.npz',allow_pickle=False)as v:X=v['c']
    assert X.dtype==np.float64 and X.shape==(177558,)and sys.byteorder=='little'
    return residual(X)
if __name__=='__main__':
    ans=check(Path(sys.argv[1]));print(json.dumps(ans,indent=1))
    p=base/'checked.json'
    if '--store'in sys.argv:
        with p.open('x')as t:json.dump(ans,t,indent=1);t.write('\n')
    else:assert json.loads(p.read_bytes())==ans
