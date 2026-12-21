"""Close only to the latest unread slot. Keep the earlier Markov evolution exact."""
from end3 import *
from numpy.polynomial import legendre as lg
def translated(kappa):
    j,l=np.indices((123,123))
    p=(rad+mom[j]+mom[l]).ravel()
    def integral(x):return np.bincount(p,x.ravel(),minlength=2*rad+1)
    a=iv[j]*iv[l]
    b=1/iv[j]+1/iv[l]
    tr=integral(a*b)/4
    hs2=integral(a)*integral(a*b*b)/16
    t=hs2-2*kappa*tr+2*kappa*kappa
    det=kappa*kappa*(kappa-tr)**2
    h=sqrt(((t+np.sqrt(np.maximum(0,t*t-4*det)))/2).max())
    op=harmonic().copy()
    off=np.arange(op.shape[1],dtype=float)
    delta=kappa*off*(off-1)-f.lin*off
    for n in range(1,len(off)):op[n,n]=n*(n-1)*h
    return op,delta
def collect(E,N):
    M=defaultdict(dict)
    for t,H in N.assignment(E).items():
        i,s,k=key(t.replace('-','/'))
        name=f.shape_name(i,s,0).split('/')[0]
        M[name][k]=H
    for name,Y in M.items():
        i,s,k=key(name+'/0')
        r=max(t for b,t in s)
        assert set(Y)==set(range(r,1+max(Y)))
        yield i,s,r,name,[Y[k]for k in sorted(Y)]
def transfer(L,H,rate):
    N=f.Nodes(10)
    A=np.zeros((len(H),10,18))
    A[:]=H
    full=np.exp(-f.h*rate[:,None]*N.u)*N.w
    M=(1-N.u)[:,None]*N.u
    Z=(1-N.u)[:,None]*N.w
    B=lg.legvander(2*(N.u[:,None]+M)-1,9)@N.inv
    Y=(np.exp(-f.h*rate[:,None,None]*M)*Z)
    T=np.einsum('rij,ijk->rik',Y,B,optimize=True)
    tail=np.zeros((len(rate),18));rows=[]
    for j in reversed(range(L)):
        v=T@A[j]+np.exp(-f.h*rate[:,None]*(1-N.u))[:,:,None]*tail[:,None,:]
        rows.append(v*f.h)
        tail=full@A[j]+np.exp(-f.h*rate)[:,None]*tail
    return np.concatenate([tail[:,None,:],*reversed(rows)],axis=1).transpose(1,0,2)
def slots(E,R,i,s,r,H,op,delta,L):
    out=np.zeros((10,1+10*L))
    for m,X in R.items():
        rate=modes(E,m)/1000.+delta[m]
        P=transfer(L,H,rate)
        out[m]=sum(support(P@a)for a in X)
    # At the latest unread slot all equal-time fields multiply before the remaining real evolution.
    b=tuple(x for x,t in s if t==r)
    early=tuple((x,0)for x,t in s if t<r)
    assert all(t==0 or t==r for x,t in s)
    U=np.zeros(10+len(b))
    for mask in product(range(2),repeat=len(b)):
        for n in range(4,10):
            U[n+len(b)-2*sum(mask)]+=out[n,0]*read_cost(E,b,mask,n)
    first=direct(i,early,r-1,np.repeat(U[:,None]**2,10,axis=1))
    tail=op[:12,:10]@out[:,1:]
    tags={f.shape_name(i,s,j+r).replace('/','-'):tail[:,10*j:10*j+10]for j in range(L)}
    v=prices(E,tags)
    endprice=sum(np.asarray(a)for a in v.values())
    endprice[-1]=first[-1]
    total=first+endprice
    total[-1]=first[-1]
    return [x.tolist()for x in (first,endprice,total)]
def optimize(prefs):
    current={k:v['start']for k,v in prefs.items()}
    best=aggregate(current,lambda _:True)
    for _ in range(4):
        for tag,arm in prefs.items():
            for opt,x in arm.items():
                if opt=='start':v=x
                else:v=x[-1]
                trial=aggregate({**current,tag:v},lambda _:True)
                if trial['total']<best['total']:
                    best=trial
                    current[tag]=v
    labels={k:next(t for t,w in prefs[k].items()if w==v or w[-1]==v)for k,v in current.items()}
    return dict(picks=labels,paid=best)
def compute(kappas=(.85,)):
    N=Time(18)
    out={}
    for E in selected():
        R=data(E)
        D=project(E,N)
        for i,s,r,name,H in collect(E,N):
            a=sum(np.asarray(D[name+'-'+str(t+r)])for t in range(len(H)))
            a[-1]/=len(H)
            v=dict(start=a.tolist())
            for x in kappas:
                op,delta=translated(x)
                v[str(x)]=slots(E,R,i,s,r,H,op,delta,len(H))
            out[name]=v
        print(code(E),optimize(out),flush=True)
    return dict(choices=out,**optimize(out))
if __name__=='__main__':
    value=compute()
    path=site/'stop.json'
    if '--store'in sys.argv:
        with path.open('x')as g:json.dump(value,g,indent=1);g.write('\n')
    else:
        old=read(path)
        np.testing.assert_allclose(old['paid']['matrix'],value['paid']['matrix'],rtol=2e-5)
