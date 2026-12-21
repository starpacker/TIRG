"""First numerical screen of the contact terms, including a spectral interpolation budget."""
from pathlib import Path
import os,sys
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_lag_sum'))
from joint import *
from scipy.fft import dct
from hashlib import sha256
from math import comb,factorial
from fractions import Fraction as F
from functools import cache
from itertools import product

reference=[150,30,300]
MAXRATE=588.
def parameters(order):
    return np.r_[reference,.5*MAXRATE*(1+np.cos((np.arange(order)+.5)*np.pi/order)),0.]

def choices(rest):
    for S in range(1,1<<len(rest)):
        other=((1<<len(rest))-1)^S
        b=tuple(rest[j]for j in range(len(rest))if S>>j&1)
        r=tuple(rest[j]for j in range(len(rest))if other>>j&1)
        for m in ([0,other] if other else [0]):
            yield S,m,b,r

def key(m,b,r):
    return code(b)+('+' if m else '-')+code(r)if r else code(b)

def columns(E,src,N,order):
    params=parameters(order)
    vals=[(p,b,tuple(r))for p,b,r in json.loads((base/code(E)/'vals.json').read_bytes())]
    table,nu=assign(E,src,vals,N)
    data={}
    for (T,p,early),a in table.items():
        for j,(i,t)in enumerate(early):
            rest=tuple(k for k,t0 in early[:j]+early[j+1:])
            lag=[moment(p,early,j,m,params,p+N.u)for m in range(1<<len(rest))]
            for S,m,b,r in choices(rest):
                # labelled positions, including both choices of a repeated d
                v=sum((-1)**u.bit_count()*lag[m|u]for u in range(1<<len(rest))if u&S==u)
                t0=(i,b,r,bool(m))
                if t0 not in data:data[t0]=np.zeros((len(params),len(vals)))
                data[t0][:-1]+=(v[:-1]*N.w)@a
                data[t0][-1]+=(abs(v[-1])*N.w)@abs(a)
    for k,A in data.items():
        i=len(reference)
        A[i:-1]=dct(A[i:-1],axis=0,type=2)/order
        A[i]/=2
        assert np.isfinite(A).all()
    return data
def norms(E,c):
    tag=code(E)
    root=base/tag
    dest,note=paths(E)
    info=json.loads(note.read_bytes())
    assert info['sha256']==sha256(dest.read_bytes()).hexdigest()
    fields=np.memmap(dest,dtype=hdtype,mode='r')
    bounds={k:np.zeros((8,len(v)))for k,v in c.items()}
    offset=0
    chunk=34000
    for j in range(info['parts']):
        data=np.fromfile(root/(str(j)+'.raw'),dtype=rawrow)
        words=data['i']>>20
        start=np.r_[0,np.flatnonzero(words[:-1]!=words[1:])+1]
        ind=data['i']%2**20
        w=fields[offset:offset+len(start)]
        offset+=len(start)
        H=w['h'];n=w['n']
        assert len(w)==len(start) and max(n)+len(E)<=8
        bins=np.r_[start,len(ind)]
        hh=csr_matrix((data['v'],ind,bins),shape=(len(start),next(iter(c.values())).shape[1]))
        Habs=hh.copy()
        Habs.data=abs(Habs.data)
        lam=np.r_[q,np.zeros(133)][H].sum(axis=1)/1000.
        packed=np.zeros(len(w),dtype=np.uint64)
        for u in range(6):
            packed=np.where(u+1<n,128*packed+1+H[:,u],packed)
        assert np.array_equal(packed,words[start])
        for k,C in c.items():
            i,b,r,creation=k
            if not r:
                weights=lam
                degree=n-1
            else:
                e=idx[r[0]]
                t=(H==(e if creation else 122-e)).sum(axis=1)
                weights=(lam/f.q(r[0]))*(t+int(creation))-t
                assert np.min(weights)>-1e-10
                weights=np.maximum(weights,0)
                degree=n.astype(int)-(0 if creation else 2)
                assert np.all(weights[degree<0]==0)
            for l in range(0,len(start),chunk):
                sl=slice(l,l+chunk)
                t=hh[sl]@C.T
                t[:,-1]=Habs[sl]@C[-1]
                for d0 in set(degree[sl]):
                    if d0<0:continue
                    ids=np.flatnonzero(degree[sl]==d0)
                    bounds[k][d0]+=weights[sl][ids]@(t[ids]**2)
    assert offset==len(fields)
    return {k:np.sqrt(v)for k,v in bounds.items()}

@cache
def derivative(B):
    r=[]
    den=prod(f.q(k)for k in B)
    for n in range(4-len(B)):
        sq=0.
        for v in product(f.ms,repeat=n):
            D=tuple(z.neg(b)for b in B)+v
            j=z.total(D)
            if j not in idx:continue
            coeff=(f.lin if len(D)==1 else -.412-.18*z.dot(*D)if len(D)==2 else -1/6)
            coeff*=factorial(len(D))/factorial(n)/den
            sq+=coeff*coeff*factorial(n)/prod(f.q(k)for k in v)
        r.append(sqrt(sq))
    return np.array(r)
def conv(X,c):
    y=np.zeros_like(X)
    for r,a in enumerate(X):
        if not np.any(a):continue
        for j,d in enumerate(c):
            for u in range(min(r,j)+1):
                k=r+j-2*u
                assert k<=7
                y[k]+=comb(r,u)*comb(j,u)*factorial(u)*sqrt(factorial(k)/factorial(r)/factorial(j))*d*a
    return y
def output(v):
    return dict(overall=np.linalg.norm(v,axis=0).tolist(),by_degree=v.tolist())
def screen(order=18,restrict=None):
    N=f.Nodes(10)
    ledger={}
    constants={}
    agg=defaultdict(lambda:np.zeros((8,len(reference)+2)))
    eps=2*(MAXRATE*.004)**order/factorial(order)
    for E,src in groups().items():
        if len(E)==1 or (restrict and code(E)not in restrict):continue
        data=columns(E,src,N,order)
        sizes=norms(E,data)
        for k,X in sizes.items():
            i,b,r,m=k
            force=derivative(b)
            constants[code(b)]=force.tolist()
            s=code(E)+'/'+f.abc[i]+'/'+key(m,b,r)
            result=conv(X,force)
            values=np.column_stack([result[:,:len(reference)],result[:,len(reference):-1].sum(axis=1)+eps*result[:,-1],eps*result[:,-1]])
            agg[f.abc[i]]+=values
            ledger[s]=output(values)
        print(code(E),{k:np.linalg.norm(v,axis=0)for k,v in agg.items()},flush=True)
    return dict(pilot=True,labels=[*reference,'OU','tail'],order=order,uniform_remainder=eps,
                force=constants,bounds={k:output(v)for k,v in agg.items()},ledger=ledger)
if __name__=='__main__':
    select=[w for w in sys.argv[1:]if not w.startswith('--')]
    result=screen(restrict=select)
    target=folder/'screen.json'
    if '--write'in sys.argv:
        assert not select
        with target.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    elif target.exists()and not select:
        old=json.loads(target.read_bytes())
        for i,d in result['bounds'].items():np.testing.assert_allclose(d['by_degree'],old['bounds'][i]['by_degree'],rtol=5e-8,atol=1e-11)
