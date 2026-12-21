"""Complete first two Wick maps and signed lag profiles. Diagnostic floats only."""
from prepare import *
from itertools import combinations_with_replacement
from math import comb
from scipy.sparse import csr_matrix

def targets(ops):
    B,A,rates,span=ops
    table=defaultdict(list)
    cases={canon(122-idx[k]for k in g)for E in groups()for n in range(len(E)+1)for g in combinations(E,n)}
    for P,slot in span.items():
        for t in range(*slot):
            w=tuple(map(int,B[t,1:1+B[t,0]]))
            if w in cases:table[w].append((P,A[t]))
    return table
def projection(E,tgt):
    """Transpose D acting on :X_E:. Pair with active antitotal momentum."""
    X=canon(122-idx[k]for k in E)
    var=f.nu(E)
    group=sym[list(f.stab(E))]
    accum=Counter()
    for n in range(len(E)+1):
        for B in sorted(set(combinations(X,n))):
            R=list(X)
            for y in B:R.remove(y)
            R=tuple(R)
            d=Counter(R)
            for P,w in tgt[B]:
                H=canon(P+R)
                coeff=prod(comb(H.count(y),t)for y,t in d.items())
                accum[H]+=w*coeff
    rows=[[]for _ in range(8)]
    for H in accum:rows[len(H)].append(H)
    ik=[];wt=[]
    for H in rows:
        if not H:continue
        I=np.asarray(H,np.uint8)
        fac=np.asarray([128**j for j in reversed(range(I.shape[1]-1))],np.uint64)
        keys=(I[:,:-1].astype(np.uint64)+1)@fac
        size=np.zeros(len(H),np.int32)
        mask=np.ones(len(H),bool)
        for g in group:
            u=(np.sort(g[I],axis=1)[:,:-1].astype(np.uint64)+1)@fac
            mask&=keys<=u
            size+=keys==u
        rep=np.flatnonzero(mask)
        ik.extend(keys[rep])
        for n in rep:
            k=H[n]
            w=accum[k]
            wt.append(var*w*sqrt(len(group)/size[n]/f.nu(tuple(f.ms[j]for j in k))))
    ik=np.array(ik+[2**63],np.uint64);wt=np.array(wt+[0.])
    order=np.argsort(ik)
    assert (np.diff(ik[order])>0).all()
    return ik[order],wt[order]
def mirror(t):
    y=tuple(max(t)-a for a in t)
    return y[:2]+canon(y[2:])
def itineraries():
    W=z.weights()
    for T,w in W.items():
        assert W[mirror(T)]==-w
        for p in range(max(T)):
            early=canon((k,l)for k,l in zip(z.legs,T)if l<=p)
            E=tuple(k for k,r in early)
            for low in combinations_with_replacement(range(max(T)-p),2):
                prior=max(T)
                g=[]
                for t in reversed((0,*low)):
                    g.append(canon((k,r)for k,r in zip(z.legs,T)if p+t<r<=prior))
                    prior=p+t
                G=tuple(tuple(k for k,r in b)for b in g)
                yield T,float(w),p,early,E,low,g,G
def assign(E,src,vals,N):
    b=defaultdict(list);freq=[]
    for j,(i,m,r)in enumerate(vals):
        b[i,m].append(j)
        v=src[i]
        pos=sum(z.q(k)for k in v[0])
        pos+=sum((1-2*((m>>j)&1))*z.q(k)for j,k in enumerate(v[1]+v[2]))
        freq.append(pos+sum(r))
    T0=defaultdict(lambda:np.zeros((N.n,len(vals))))
    for T,w,p,early,F,low,g,G in itineraries():
        if F!=E:continue
        i=src.index(G)
        for mask in range(1<<(len(g[1])+len(g[2]))):
            ids=b.get((i,mask))
            if not ids:continue
            c=sum(z.q(k)*(r-p-N.u)for k,r in g[0])
            c+=sum((1-2*((mask>>j)&1))*z.q(k)*(r-p-N.u)for j,(k,r)in enumerate(g[1]+g[2]))
            sc=1e6*f.h*w*np.exp(-c/z.D)
            Or=np.array([N.ordered(low,vals[j][-1])for j in ids])
            T0[T,p,early][:,ids]+=sc[:,None]*Or.T
    return T0,np.asarray(freq)
def distances(N,S,words):
    """Integrate 1{lambda <= u+t} column by column, time measured in frames."""
    Y=defaultdict(lambda:np.zeros((3,4,N.n)))
    B=N.transfer(0,False)
    for (T,p,early),val in words.items():
        for k,l in early:
            ix=f.root.index(k)
            Y[T][ix,:p-l]+=f.h*(N.w@val)
            Y[T][ix,p-l]+=f.h*(B@val)
    return Y
def roots(vals):
    return np.array([sum((v for k,v in vals.items()if k[0]==c),np.zeros(10))for c in 'acd'])
def reduce(N,E,src,vals,M,info,projected):
    T0,nu=assign(E,src,vals,N)
    # Check scalar jumps against homogeneous Wick degree and rate support.
    M=csr_matrix(M)
    r,c=M.nonzero()
    assert np.array_equal(nu[r],nu[c])
    d0=np.array([next(n for n in range(1,8)if (t-n*2974)%9000==0) for t in nu])
    assert np.min(nu)>0
    B=defaultdict(lambda:np.zeros((N.n,len(vals))))
    end=np.zeros(len(vals))
    y={}
    end0=0.
    for (T,p,early),val in T0.items():
        B[p,early]+=val
        fac=np.exp(-sum(z.q(k)*(p-l+N.u)for k,l in early)/z.D)
        end+=(N.w*fac)@val
        y[T,p,early]=fac*(val@projected)
        end0+=N.w@y[T,p,early]
    lag=distances(N,E,y)
    _,marks,tol=N.reverse(E,range(len(vals)),dict(B),check=False)
    assert abs(end@projected-end0)<1e-6
    # The OU-closed time integral must match the same projection applied after reverse transfer.
    for i in E:
        val=0.
        for (k,s,l),t in marks.items():
            if k!=i:continue
            rate=z.q(i)*(l+N.u)
            for j,w in s:rate+=z.q(j)*(l+N.u-w)
            # With positive future frame offsets the first transfer has already
            # integrated over marker time y. Undo its scalar mean damping,
            # because the added X_i and simultaneous marks exactly cancel it.
            R=(z.q(i)+sum(z.q(j) for j,w in s if not w))/z.D
            factor=R/(-np.expm1(-R)) if any(w for j,w in s) else 1.
            val+=factor*(N.w*np.exp(-rate/z.D))@(t@projected)
        check=sum((v[f.root.index(i)]@N.w).sum()for v in lag.values())
        assert abs(val-check)<2e-7,(val,check)
    def sums(X):
        sq=X*(M@X.T).T
        a=np.stack([sq[:,d0==j].sum(axis=1)for j in range(1,8)])
        assert np.min(a)>-1e-7
        return np.sqrt(np.maximum(np.vstack([a,a.sum(axis=0),sq@(nu/1000),sq@(nu/1000)**2]),0))
    pre={}
    for k,t in marks.items():
        v=sums(t)@N.w/sqrt(prod(f.q(i)for i,r in k[1]))
        pre[f.shape_name(*k)]=v
    point=sums(end[None,:])[:,0]/sqrt(prod(f.q(k)for k in E))
    info.update(rate_count=len(set(nu)),couplings=M.nnz,marks=len(marks),histories=len(B),
                gaussian_projection=float(end0),pre_endpoint=point.tolist(),pre_lags=roots(pre).tolist(),
                reverse_error=tol)
    return info,pre,lag
def aggregated(N,L):
    W=z.weights()
    by=defaultdict(list)
    for t in W:
        r=mirror(t)
        if t>r:continue
        l=L[t];v=L[r]
        for name,H in [('separate_abs',abs(l)+abs(v)),('pair_abs',abs(l+v)),('pair_signed',l+v)]:
            by[name].append(H)
    combined=sum(by['pair_signed'])
    w=np.sqrt([f.q(i) for i in f.root])
    def measure(x):return ((x@N.w).sum(axis=1)*w).tolist()
    out={name:measure(sum(x))for name,x in by.items()}
    out.update(merged_abs=measure(abs(combined)),
        per_pair=[dict(t=t,mirror=mirror(t),separate=measure(abs(L[t])+abs(L[mirror(t)])),
                       paired=measure(abs(L[t]+L[mirror(t)])))for t in W if t<mirror(t)])
    return out
def run(n=10,select=None):
    N=f.Nodes(n)
    src=raw()
    tgt=targets(src)
    allinfo={};tot={};L=defaultdict(lambda:np.zeros((3,4,N.n)))
    with compiled()as api:
        for E,c in sorted(groups().items(),key=lambda x:len(x[0])):
            if select and code(E)not in select:continue
            k=code(E)
            proj=projection(E,tgt)
            vals,M,info,pj=calculate(api,E,c,src,proj)
            row,pre,lag=reduce(N,E,c,vals,M,info,pj)
            del M
            allinfo[k]=row
            print(k,'gamma',row['gaussian_projection'],'pre',row['pre_endpoint'][7],'lag',roots(pre)[:,7],flush=True)
            assert not pre.keys()&tot.keys()
            tot.update(pre)
            for t,v in lag.items():L[t]+=v
    summary=aggregated(N,L)
    out=dict(nodes=n,pilot=True,groups=allinfo,pre_lags=roots(tot).tolist(),linear=summary)
    print({k:v for k,v in summary.items()if k!='per_pair'})
    print('pre',roots(tot))
    return out
if __name__=='__main__':
    select=[x for x in sys.argv[1:]if not x.startswith('-')]
    ans=run(select=select)
    if select:sys.exit()
    dest=home/'profile.json'
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as out:json.dump(ans,out,indent=1);out.write('\n')
    else:
        data=json.loads(dest.read_bytes())
        np.testing.assert_allclose(data['pre_lags'],ans['pre_lags'],rtol=2e-9)
        for k in ['separate_abs','pair_abs','pair_signed','merged_abs']:
            np.testing.assert_allclose(data['linear'][k],ans['linear'][k],rtol=2e-9,atol=1e-11)
