"""A low-rank frequency majorant for repeated real propagation, no truncation of OU frequency."""
from norms import *
from tracer import schedules_by_mark
from itertools import product,combinations_with_replacement
from tighter import circular

def fock():
    Y=np.zeros((14,12))
    val=Counter()
    for (P,Q),v in f.vertices().items():
        p=tuple(f.ix[list(P)].sum(axis=0))
        a,b=len(P),len(Q)
        def pm(H):return factorial(len(H))/prod(factorial(t)for t in Counter(H).values())
        val[a,b,p]+=v**2/(pm(P)*pm(Q))
    bounds=Counter()
    for (a,b,p),s in val.items():bounds[a,b]=max(bounds[a,b],sqrt(s))
    for (a,b),v in bounds.items():
        for n in range(a,12):
            k=n-a+b
            if k:Y[k,n]+=v*sqrt(factorial(n)*factorial(k))/factorial(n-a)
    np.testing.assert_allclose(Y[:10,:8],np.asarray(json.loads((local/'middle5.json').read_bytes())['op']),rtol=2e-13)
    return Y

def root(M):
    d,U=np.linalg.eigh((M+M.T)/2)
    return U*np.sqrt(np.maximum(0,d))
def support(V):
    # t x λ x m.  Estimate optimal Q in the 18-dimensional projected support.
    weights=np.full(V.shape[:2],1./V.shape[1])
    ans=np.full(len(V),np.inf)
    for _ in range(4):
        M=V.transpose(0,2,1)@(weights[:,:,None]*V)
        d,U=np.linalg.eigh(M)
        unit=np.maximum(d[:,-1:],1e-280)
        r=np.sqrt(np.maximum(d,unit*1.e-15))
        factor=(((V@U)**2)/r[:,None,:]).sum(axis=2)
        val=r.sum(axis=1)*factor.max(axis=1)
        ans=np.minimum(ans,val)
        ratio=factor/np.maximum(factor.max(axis=1,keepdims=True),1e-200)
        weights*=ratio**6
        weights+=1e-13
        weights/=weights.sum(axis=1,keepdims=True)
    return np.sqrt(ans)
@cache
def counts(k,n):
    a=np.asarray(list(combinations_with_replacement(range(k),n)))
    return np.column_stack([(a==u).sum(axis=1)for u in range(k)])
@cache
def read_cost(E,read,mask,m):
    # Average over the entire stabilizer of the original late root before introducing a readout.
    sym0=sym[list(f.stab((active(E),)))]
    modes=[idx[j]if not r else 122-idx[j]for j,r in zip(read,mask)]
    occ=sym0[:,modes]
    c,val=np.unique(occ,return_inverse=True)
    data=counts(len(c),m)[:,val.reshape(occ.shape)]
    a=np.ones(data.shape[:2])
    for j,(tag,r)in enumerate(zip(read,mask)):
        seen=sum((1-2*mask[l])for l in range(j)if modes[l]==modes[j])
        a*=np.maximum(0.,data[:,:,j]+seen+1-r)/f.q(tag)
    return sqrt(np.max(a.mean(axis=1)))
def op_series(N,rates):
    W=[]
    for t in N.x:
        s=t*N.quad.u
        m=N.interp(s)
        W.append((np.exp(-(rates[:,None]/z.D)*(t-s))*N.quad.w*t*f.h)@m)
    return np.stack(W,axis=1)
def power_rows(E,N,op):
    source=transfers(E,N)
    ids,_,V,_=arrays(E,N)
    older=direct_terms(E,ids,V)
    waves=defaultdict(list)
    for (n,b),g in source.items():
        R=root(g)
        for m in range(4,10):
            if op[m,n+b-1]:waves[m].append(op[m,n+b-1]*R)
    for (n,b),g in older.items():
        waves[n+b-1].append(root(g))
    return waves
def modes(E,m):
    first=sum(abs(t)for t in active(E))
    return 2974*m+9000*np.arange(first,9*m+1,2)
def admissible(rates,E,m,read,mask):
    taken=tuple(j for j,t in zip(read,mask)if t)
    v=rates-sum(z.q(j)for j in taken)-2974*(m-len(taken))
    k=z.total((active(E),)+taken)
    return (v>=9000*sum(map(abs,k))) & (v<=81000*(m-len(taken)))
def intermediate(E):
    return sorted(set(tuple(i for i,r in e if not r)for e,T,b,w in schedules(E)if b))
def total(E,N,op):
    wave=power_rows(E,N,op)
    slots=intermediate(E)
    middle={A:np.zeros((12,30)) for A in slots}
    last=N.assignment(E)
    front={i:np.zeros(12)for i in set(E)}
    delayed={t:np.zeros((10,10))for t in last}
    for m,P in sorted(wave.items()):
        rates=modes(E,m)
        time=op_series(N,rates)
        tags=sorted(last)
        T=np.concatenate([last[t]for t in tags])
        C=[]
        def register(M,charge):
            C.append((M,charge))
        A=np.einsum('ti,rij->trj',T,time,optimize=True)
        for j,t in enumerate(tags):
            register(A[10*j:10*j+10],(delayed[t][m],1.))
        for i in set(E):
            read=list(E);read.remove(i)
            for mask in product(range(2),repeat=2):
                ok=admissible(rates,E,m,read,mask)
                M=np.zeros((len(rates),len(N.x)))
                if ok.any():M[ok]=schedules_by_mark(E,N,rates[ok],i,mask)
                v=np.einsum('ri,rij->rj',M,time)
                r=m+2-2*sum(mask)
                s=read_cost(E,tuple(read),mask,m)
                register(v[None,:,:],(front[i][r:r+1],s))
        for B in slots:
            read=list(E)
            for i in B:read.remove(i)
            W=frames(E,N,None,B)
            for mask in product(range(2),repeat=len(read)):
                delta=sum(z.q(b)*(1-2*x) for b,x in zip(read,mask))
                M=lag(B,(rates+delta)/1000.)
                M[~admissible(rates,E,m,read,mask)]=0.
                v=np.einsum('rti,rih->trh',M,W.T@time,optimize=True)
                r=m+len(read)-2*sum(mask)
                s=read_cost(E,tuple(read),mask,m)
                register(v,(middle[B][r],s))
        X=np.concatenate([x for x,k in C])
        bound=sum(support(X@R)for R in P)
        j=0
        for M,(Y,c) in C:
            Y+=c*bound[j:j+len(M)]
            j+=len(M)
    return front,{k:op[:12,:10]@v for k,v in delayed.items()},{B:op@v for B,v in middle.items()}
def compute_price():
    N=Time(18)
    op=fock()
    ends=defaultdict(list)
    latest={};mid={}
    for E in selected():
        a,b,c=total(E,N,op)
        print(code(E),a,flush=True)
        for i,t in a.items():ends[i].append(t)
        for tag,V in b.items():latest[tag]=direct(*key(tag.replace('-','/')),V**2).tolist()
        for h,W in c.items():
            values=price(h,W**2)
            for k,v in values.items():
                if k not in mid:mid[k]=v
                else:mid[k][:3]=list(np.array(mid[k][:3])+np.array(v[:3]))
    matrix=np.zeros((3,4))
    # No positive propagation interval remains at the endpoint.
    for j,i in enumerate(f.root):
        G=sum(ends[i])[:,None]**2
        field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
        norm=lambda p:float(circular(G,p)[0])
        matrix[j]=[norm(2),norm(4),min(norm(1/(.5-1/t))*float(field[str(t)])for t in range(4,25,2)),float(field['2'])]
    parts=dict(end=fees(matrix),latest=aggregate(latest,lambda _:True),middle=aggregate(mid,lambda _:True))
    net=sum(np.array(v['matrix'])for v in parts.values());net[:,3]/=3
    print({k:v['total']for k,v in parts.items()},fees(net))
    return dict(endpoint={f.abc[i]:sum(v).tolist()for i,v in ends.items()},parts=parts,all=fees(net))
if __name__=='__main__':
    r=compute_price()
    p=stage/'ellipse.json'
    if '--store'in sys.argv:
        with p.open('x')as g:json.dump(r,g,indent=1);g.write('\n')
    else:
        old=json.loads(p.read_bytes())
        for k,s in r['parts'].items():np.testing.assert_allclose(s['matrix'],old['parts'][k]['matrix'],rtol=1e-5,atol=1e-10)
