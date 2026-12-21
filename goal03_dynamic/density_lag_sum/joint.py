"""Analytic lag integration after fixed OU propagation and the first common true residual."""
from sweep import *
def int_exp(rate,t):
    return np.where(rate==0.,t,-np.expm1(-rate*t)/np.where(rate==0.,1.,rate))
def moment(p,early,j,m,lam,x):
    # Integrate the fixed R projection over lag in [0,x-t_i] at fixed x.
    rest=early[:j]+early[j+1:];i,t=early[j]
    L=x-t
    fac=np.exp(-f.h*sum(f.q(b)*(x-a) for b,a in early))
    rate=f.h*(lam[:,None]-f.q(i))
    breaks=[(x-a,f.q(b))for k,(b,a)in enumerate(rest)if m>>k&1]
    cuts=sorted({a for k,(b,a)in enumerate(rest)if m>>k&1 and a>t},reverse=True)
    s=0;value=0
    for u in [x-a for a in cuts]+[L]:
        r0=rate-2*f.h*sum(qb*(y>s)for y,qb in breaks)
        w=np.exp(-rate*s+2*f.h*sum(qb*np.minimum(y,s)for y,qb in breaks))
        value+=w*int_exp(r0,u-s)
        s=u
    return f.h*value*fac
def common(p,early,j,m,lam,x,lag):
    # All nonmarked legs first arrive later than the cut t=y+lag.
    rest=early[:j]+early[j+1:];i,t=early[j]
    rate=f.h*(lam[:,None,None]-f.q(i))
    x=x[None,None,:]
    lag=lag[None,:,None]
    a=x-min(q for b,q in rest)if rest else 0.
    length=np.maximum(0.,x-t-lag-a)
    d=-sum(f.q(b)*(x-y)for b,y in early)
    d+=2*sum(f.q(b)*(x-y)for k,(b,y)in enumerate(rest)if m>>k&1)
    return f.h**2*np.exp(f.h*(d+f.q(i)*lag)-rate*a)*int_exp(rate,length)
def integrated(T,N,i,ids,M,d,acc):
    # Collapse original T with equal absolute early times before applying M.
    by=defaultdict(lambda:np.zeros_like(next(iter(T.values()))))
    for (t,p,early),a in T.items():by[p,early]+=a
    W=[split(int(a))for a in ids]
    lm=np.array([parse(i,H)[1]for mask,H in W])
    groups={m:np.flatnonzero(ids%4==m)for m in range(4)if (ids%4==m).any()}
    reduced={}
    for m,idx in groups.items():
        lam,inv=np.unique(lm[idx],return_inverse=True)
        reduced[m]=(lam,inv)
    val=np.zeros((len(W),1+4*N.n))
    for (p,early),a in by.items():
        B=M@a.T
        for j,(b,t)in enumerate(early):
            if b!=i:continue
            for m,idx in groups.items():
                lam,inv=reduced[m]
                A=B[idx]
                v=moment(p,early,j,m,lam,p+N.u)
                val[idx,0]+=(v[inv]*A)@N.w
                # If E={i}, x>t+lag may split an exposure cell. Integrate the
                # admissible interval by shifting the Gauss nodes and interpolating U.
                C=np.zeros((len(lam),4*N.n,N.n))
                if len(early)>1:
                    lag=(np.arange(4)[:,None]+N.u).reshape(-1)
                    C[:]=common(p,early,j,m,lam,p+N.u,lag)*N.w
                else:
                    for k in range(p-t+1):
                        cols=slice(k*N.n,(k+1)*N.n)
                        if k<p-t:C[:,cols]=common(p,early,j,m,lam,p+N.u,k+N.u)*N.w
                        else:
                            for s,u in enumerate(N.u):
                                y=u+(1-u)*N.u
                                L=legendre.legvander(2*y-1,N.n-1)@N.inv
                                c=common(p,early,j,m,lam,p+y,np.array([k+u]))
                                C[:,k*N.n+s]=(c[:,0]*(1-u)*N.w)@L
                for a0 in range(0,len(idx),400):
                    r=slice(a0,a0+400)
                    val[idx[r],1:]+=np.einsum('rtu,ru->rt',C[inv[r]],A[r])
    for (m,H),v in zip(W,val):acc[H]+=v
def compute2(d):
    N=f.Nodes(10)
    ops=raw()
    merged=defaultdict(lambda:defaultdict(lambda:np.zeros(1+4*N.n)))
    with native()as api:
        for E,src in sorted(groups().items(),key=lambda x:-len(x[0])):
            T0,mat,seen=collect(api,E,src,ops,N,d)
            print(code(E),[(code([i]),m.shape,m.nnz,seen[i])for i,(k,m)in mat.items()],flush=True)
            for i,(ids,M)in mat.items():integrated(T0,N,i,ids,M,d,merged[i])
            del T0,mat
    return {f.abc[i]:{bytes(H).hex():v.tolist()for H,v in rows.items()} for i,rows in merged.items()}
def audit(result):
    old=json.loads((here/'pilot3.json').read_bytes())
    N=f.Nodes(10)
    out={}
    for i in f.root:
        label=f.abc[i];rows=result[label];out[label]={}
        for n in sorted({len(k)//2 for k in rows}):
            V=[np.array(v)*parse(i,tuple(bytes.fromhex(k)))[2] for k,v in rows.items()if len(k)==2*n]
            norm=np.linalg.norm(V,axis=0)
            s=float(norm[0]);r=float((norm[1:].reshape(4,N.n)@N.w).sum())
            if n<=3:assert abs(s-old[label][str(n)]['integrated'])<2e-7
            out[label][n]=[s,r]
        print(label,out[label],flush=True)
    return out
def command(d):
    dest=here/('signed'+str(d)+'.json')
    if '--fast'in sys.argv:result=json.loads(dest.read_bytes())
    else:result=compute2(d)
    audit(result)
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(result,g,separators=(',',':'));g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        for k,v in old.items():
            for h,x in v.items():np.testing.assert_allclose(x,result[k][h],rtol=5e-7,atol=1e-8)
if __name__=='__main__':command(3)
