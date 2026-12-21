"""Price the common no-unread-leg Duhamel kernel and collapse OU static terms."""
from joint import *
from five import table
from math import factorial
def fixed(i,ops):
    # D_i times a test, so the derivative slot is external and not annihilated from H.
    B,v,r,span=ops
    d=defaultdict(float)
    for t in range(*span[idx[i],]):
        w=tuple(map(int,B[t,1:1+B[t,0]]))
        for mask in range(1<<len(w)):
            a=canon(122-j for l,j in enumerate(w)if mask>>l&1)
            b=tuple(j for l,j in enumerate(w)if not (mask>>l&1))
            d[a,b]+=v[t]*prod(factorial(n)*iv[k]**n for k,n in Counter(a).items())
    tab=defaultdict(list)
    for (a,b),x in d.items():tab[a].append((b,x))
    levels=np.zeros((128**3,2),np.int32)
    tokens=[];c=[]
    for a,V in tab.items():
        key=0
        for j in a:key=128*key+j+1
        levels[key]=len(c),len(c)+len(V)
        for b,t in sorted(V,key=lambda m:len(m[0])):
            tokens.append([len(b),*b,*([0]*(3-len(b))),3+len(b)])
            c.append(t)
    return levels,np.asarray(tokens,np.uint8),np.asarray(c)

def prop(api,t,H,i,frame,rem=()):
    k,states,val=t
    group=sym if frame else sym[list(f.stab((i,)+rem))]
    buf=np.zeros(len(H),hdtype)
    for n,w in enumerate(H):
        buf[n]['n']=len(w)
        buf[n]['h'][:len(w)]=w
    out=np.empty(2700000,dtype=rawrow)
    args=(np.empty(0,np.uint8),group,f.ix.astype(np.int32),iv,k,states,val)
    mats=[]
    p=0;step=240
    while p<len(H):
        rows=buf[p:p+step]
        m=api(len(rows),-6 if frame else 6,0,len(group),len(out),*(v.ctypes.data for v in (*args,rows,out)))
        if m==-1:
            assert step>1
            step//=2
            continue
        assert m>=0,m
        keys=out['i'][:m]
        assert not (keys%4).any()
        rows0=keys>>44
        names=(keys%(2**44))>>2
        mats.append((names.astype(np.uint64),rows0.astype(np.int32)+p,out['v'][:m].copy()))
        p+=len(rows)
    a,b,c=(np.concatenate(v)for v in zip(*mats))
    ids,sel=np.unique(a,return_inverse=True)
    M=coo_matrix((c,(sel,b)),shape=(len(ids),len(H))).tocsr()
    return ids,M
def digest(x,d):
    H=np.zeros((len(x),d),np.uint8)
    for t in reversed(range(d)):H[:,t]=(x>>(7*(d-t-1)))%128
    mat=(H.astype(int)-1)
    return mat
def encode(V):
    k=np.zeros(len(V),np.uint64)
    for j in range(V.shape[1]):k=k*128+V[:,j]+1
    return k
def closed(H):
    # Representative under the full group. Includes the empty word.
    v=np.empty((len(H),max(map(len,H))),np.uint8)
    v[:]=255
    for i,t in enumerate(H):v[i,:len(t)]=tuple(t)
    grp=np.c_[sym,np.full((len(sym),133),255,np.uint8)]
    key=np.full(len(v),2**63,np.uint64)
    for g in grp:
        h=np.sort(g[v],axis=1)
        w=np.zeros(len(v),np.uint64)
        for j in range(h.shape[1]):w=np.where(h[:,j]<255,w*128+h[:,j]+1,w)
        key=np.minimum(key,w)
    return key
def metrics(ids,i,rem=()):
    H=digest(ids,6)
    valid=H>=0
    dims=valid.sum(axis=1)
    group=sym if i is None else sym[list(f.stab((i,)+rem))]
    matrix=np.c_[np.zeros(len(group),np.int32),group+1]
    count=np.zeros(len(ids),int)
    for g in matrix:count+=np.all(H+1==np.sort(g[H+1],axis=1),axis=1)
    assert np.all(len(group)%count==0)
    w=np.prod(np.where(valid,iv[H],1.),axis=1)
    for t in range(1,6):w*=1+valid[:,t]*(H[:,:t]==H[:,t,None]).sum(axis=1)
    rate=np.sum(np.where(valid,q[H],0),axis=1)/1000.
    momentum=(f.ix[H]*valid[:,:,None]).sum(axis=1)
    assert np.all(momentum==(np.array([0,0,0]) if i is None else -np.array(z.total((i,)+rem))))
    return dims,rate,w*count/len(group)
def fees(matrix):
    old=f.read('density_mark_center/camera_checked.json')
    N=float(old['N_camera']);sig=float(old['sigma'])
    V=f.read('density_multiplier_t/inputs.json')
    tau=sqrt(float(f.read('hodge_force/checked.json')['i_(D-U) H']['total_energy_upper'])+sig*sqrt(float(V['variance'])))
    k=np.array([9.,45.,18.]);xi=4*k/(k+f.m)**2
    d=np.array([6,24,12])
    A,T,G,g=np.asarray(matrix).T
    fees=[sqrt(N*sum(A*A/d/xi)),tau/2*sqrt(sum((A*A+sig*T*T)/d)),.5*(A@g+sig*sum(G))]
    return dict(matrix=np.asarray(matrix).tolist(),fees=fees,total=sum(fees))
def charge(A,i):
    N=f.Nodes(10)
    L=9*sum(map(abs,i))+f.m*max(map(abs,i))
    field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
    t=f.h*(np.arange(4)[:,None]+N.u).reshape(-1)if A.shape[1]>1 else np.zeros(1)
    w=np.tile(N.w,4)if A.shape[1]>1 else np.ones(1)
    def norm(p):
        rate=max(0.,min((2*b-(4*(1-1/p)-2*e)*L)/p for b,e in [(40.497,.68261479),(43.27802432937124,.632310375)]))
        return float(w@(np.exp(rate*t)*np.sqrt(((p-1)**np.arange(len(A)))@A)))
    return [norm(2),norm(4),min(float(field[str(r)])*norm(1/(.5-1/r)) for r in range(4,25,2)),float(field['2'])]
def ou_static(O):
    keys,M=table()
    baseline=json.loads((home/'five.json').read_bytes())
    mapping={int(k):j for j,k in enumerate(closed(keys))}
    vals=np.zeros(len(keys));six=Counter()
    for k,c in O.items():
        if k in mapping:vals[mapping[k]]+=c
        else:six[k]+=c
    W=np.array([sqrt(f.nu(tuple(f.ms[j]for j in H))/len({canon(g[list(H)])for g in sym}))for H in keys])
    lam=np.array([sum(f.q(f.ms[j])for j in H)for H in keys])
    from scipy.sparse.linalg import gmres
    B=(-M[1:]).multiply(W[1:,None]).multiply(1/(W[1:]*lam[1:])[None,:]).tocsr()
    y,ok=gmres(B,W[1:]*vals[1:],rtol=2e-13,atol=0.,restart=35,maxiter=12)
    assert ok==0
    psi=y/(W[1:]*lam[1:])
    correction=vals+M@psi
    assert np.linalg.norm(correction[1:]*W[1:])<1e-9
    keys6=np.asarray(list(six),np.uint64);_,rate6,w6=metrics(keys6,None)
    assert (keys6>=128**5).all()
    val6=np.asarray(list(six.values()))
    if '--store'in sys.argv and not (base/'marker3.npz').exists():
        np.savez(base/'marker3.npz',values=vals,psi=psi,h6=digest(keys6,6).astype('u1'),f6=val6)
    e2=np.bincount(list(map(len,keys)),weights=(vals*W)**2)
    return dict(n2=[*e2,float((val6**2)@w6)],initial=float(vals[0]),shift=float(correction[0]),
                combined=float(baseline['center']+correction[0]),negative6=float((val6**2)@(w6/rate6)))
def measure():
    inp=json.loads((here/'signed3.json').read_bytes())
    total=Counter()
    first=[];second=[]
    ops=raw();d4=spans_array((),ops)
    with native()as api:
        for i in f.root:
            b=inp[f.abc[i]]
            H=[tuple(bytes.fromhex(k))for k in b]
            v=np.array(list(b.values()))
            U=np.zeros((4,1))
            for k,t in zip(H,v):U[len(k),0]+=t[0]**2*parse(i,k)[2]**2
            first.append(charge(U,i))
            ids,A=prop(api,d4,H,i,False)
            n,lam,w=metrics(ids,i)
            G=np.zeros((7,40))
            for start in range(0,len(ids),12000):
                a=slice(start,start+12000)
                z=A[a]@v[:,1:]
                for j in range(1,7):G[j]+=(w[a]*(n[a]==j))@(z*z)
            second.append(charge(G,i))
            print(f.abc[i],len(ids),first[-1],second[-1],flush=True)
            del ids,A
            ids,B=prop(api,fixed(i,ops),H,i,True)
            for k,x in zip(ids,B@v[:,0]):total[int(k)]-=x
            for k,x in zip(closed([t+(idx[i],)for t in H]),v[:,0]):total[int(k)]+=2*f.q(i)*x
            del ids,B
    return dict(ou=fees(first),residual_no_unread=fees(second),static=ou_static(total))
if __name__=='__main__':
    data=measure()
    print(data)
    dest=here/'fees.json'
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        for key,v in data.items():
            for k,x in v.items():np.testing.assert_allclose(x,old[key][k],rtol=1e-8,atol=1e-9)
