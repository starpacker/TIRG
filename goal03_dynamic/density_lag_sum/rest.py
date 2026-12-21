"""Common lag projection when at least one early slot remains at or before the D4 cut."""
from account import *
def frame(N,k,j,cut):
    if cut:
        v=N.u[j]
        x=v+(1-v)*N.u
        L=legendre.legvander(2*x-1,N.n-1)@N.inv
        return k+x,(1-v)*N.w[:,None]*L
    return k+N.u,np.diag(N.w)
def weight(N,omega,m,p,act,V,k,early=None):
    # act is entirely at y in case 1, and straddles y in case 2.
    rate=np.array(omega)[:,None]
    Q=sum(f.q(b)for b,r in act)
    T=max(u for b,u in act)
    M=np.zeros((len(rate),N.n,N.n))
    for j,v in enumerate(N.u):
        if early is None:
            ell=k+v
            x,B=frame(N,p,j,not V and k==p-T)
            lo=x-min(t for b,t in V) if V else 0.
            lag=x-T-ell-lo
            if lag.max()<=0:continue
            assert lag.min()>=0
            a=f.h*(rate-Q)
            c=np.exp(-f.h*sum(f.q(b)*(x-r)for b,r in act)+f.h*Q*ell-a*lo)
            c*=int_exp(a,lag)
        else:
            y0=early
            y1=y0+k
            x,B=frame(N,p,j,p==y1)
            earlyA=[(b,r)for b,r in act if r<=y0]
            R=sum(f.q(b)for b,r in earlyA)*f.h
            rho=np.exp(-f.h*sum(f.q(b)*(y0-r)for b,r in earlyA))*(-np.expm1(-R))/R
            c=rho*np.exp(-f.h*rate*(x-y1-v))
        for a,(b,r)in enumerate(V):
            c*=np.exp(f.h*(1 if m>>a&1 else -1)*f.q(b)*(x-r))
        M[:,j]=f.h**2*(c@B)
    return M
def each(early,p):
    # g is the first repeated readout cell immediately at or before t.
    for T in sorted({t for b,t in early}):
        A=tuple((b,r)for b,r in early if r<=T)
        if len(A)<2:continue
        V=tuple((b,r)for b,r in early if r>T)
        for k in range(min(r for b,r in V)-T if V else p-T+1):
            yield A,V,k,None
    for ell in range(p):
        for k in range(1,p-ell+1):
            A=tuple((b,r)for b,r in early if r<=ell+k)
            V=tuple((b,r)for b,r in early if r>ell+k)
            if not any(r<=ell for b,r in A)or not any(r>ell for b,r in A):continue
            yield A,V,k,ell
def project(N,T,mat,target):
    by=defaultdict(lambda:np.zeros_like(next(iter(T.values()))))
    for (t,p,early),a in T.items():by[p,early]+=a
    for e,(ids,M)in mat.items():
        W=[split(int(x))for x in ids]
        H=[h for m,h in W]
        cols=sorted(set(H));words={h:n for n,h in enumerate(cols)}
        lm=np.array([sum(int(q[j])for j in h)/1000 for h in H])
        groups={}
        for m in sorted(set(m for m,h in W)):
            ix=np.flatnonzero(ids%4==m)
            rates,inv=np.unique(lm[ix],return_inverse=True)
            groups[m]=tuple(rates),ix,inv,[words[H[x]]for x in ix]
        streams=defaultdict(lambda:np.zeros((len(cols),N.n)))
        for (p,early),a in by.items():
            L=M@a.T
            for A,V,k,y in each(early,p):
                if tuple(b for b,t in A)!=e:continue
                data=np.zeros((len(cols),N.n))
                for m,(rates,ix,inv,idx0)in groups.items():
                    Wt=weight(N,rates,m,p,A,V,k,y)
                    data[idx0]+=np.einsum('ijk,ik->ij',Wt[inv],L[ix])
                for j,(i,t)in enumerate(A):
                    if y is not None and t>y:continue
                    labels=tuple((b,0 if y is None else max(0,r-y))for b,r in A[:j]+A[j+1:])
                    streams[i,labels,k]+=data
        for key,data in streams.items():
            for h,v in zip(cols,data):target[key][h]+=v
def build():
    N=f.Nodes(10);ops=raw()
    out=defaultdict(lambda:defaultdict(lambda:np.zeros(N.n)))
    with native()as api:
        for E,src in groups().items():
            if len(E)<2:continue
            T,mat,seen=collect(api,E,src,ops,N,3,partial=True)
            print(code(E),{code(k):v for k,v in seen.items()},flush=True)
            project(N,T,mat,out)
    return out
def scalar(key,energy):
    i,s,k=key
    # Prior gamma-Lp estimates, with integer-cell duration as an upper endpoint.
    N=f.Nodes(10)
    field=f.read('density_multiplier_t/inputs.json')['moments'][str(tuple(sorted(map(abs,i))))]
    def term(a,mult):
        best=np.inf
        for t in range(12,117,4):
            g=a-len(s)/t
            if g<=0:continue
            cost=f.shift(i,s,k,a,t)
            q2=(1/g-1)**np.arange(len(energy))
            v=cost*float(np.sqrt(q2@energy)@N.w)
            best=min(best,v)
        return best*mult
    return [term(.5,1.),term(.25,1.),min(term(.5-1/t,float(field[str(t)]))for t in range(4,25,2)),float(field['2'])]
def price(merged):
    groups=defaultdict(list)
    for key,t in merged.items():
        i,s,k=key
        groups[canon((i,)+tuple(j for j,r in s))].append(key)
    ops=raw();d4=spans_array((),ops)
    fees0={};kern={}
    with native()as api:
        for E,items in groups.items():
            H=sorted(set(h for key in items for h in merged[key]))
            i=E[0]
            ids,M=prop(api,d4,H,i,False,E[1:])
            n,lam,w=metrics(ids,i,E[1:])
            for key in items:
                V=np.stack([merged[key][h]for h in H])
                G=np.zeros((7,10))
                for a in range(0,len(ids),15000):
                    b=slice(a,a+15000)
                    y=M[b]@V
                    for r in range(1,6):G[r]+=(w[b]*(n[b]==r))@(y*y)
                fees0[f.shape_name(*key)]=scalar(key,G)
                kern[f.shape_name(*key)]=G.tolist()
            print('fee',code(E),len(H),len(items),len(ids),flush=True)
    return fees0,kern
def aggregate(rows,func):
    old=json.loads((here/'fees.json').read_bytes())['residual_no_unread']['matrix']
    G=np.zeros((3,4));G[:,3]=np.array(old)[:,3]
    for k,v in rows.items():
        if func(k):G['acd'.index(k[0]),:3]+=v[:3]
    return fees(G)
def run():
    if '--fast'in sys.argv:
        base0=json.loads((here/'partial.json').read_bytes())
        def key(s):
            r={b:k for k,b in f.abc.items()}
            t,n=s.split('/')
            return r[t[0]],tuple((r[t[j]],int(t[j+1]))for j in range(1,len(t),2)),int(n)
        kernel=base0['kernel']
        rows={k:scalar(key(k),np.array(v))for k,v in kernel.items()}
    else:rows,kernel=price(build())
    aa=aggregate(rows,lambda _:True)
    direct=aggregate(rows,lambda t:set(t.split('/')[0])<=set('acd0'))
    mid=aggregate(rows,lambda t:bool(set(t.split('/')[0])&set('123')))
    prev=np.array(json.loads((here/'fees.json').read_bytes())['residual_no_unread']['matrix'])
    agg=np.asarray(aa['matrix']).copy()
    agg[:,:3]+=prev[:,:3]
    out=dict(all=fees(agg),with_legs=aa,without_intermediate=direct,intermediate=mid,rows=rows,kernel=kernel)
    print({k:v for k,v in out.items()if k not in {'rows','kernel'}})
    dest=here/'partial.json'
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii')as g:json.dump(out,g,indent=1);g.write('\n')
    else:
        ref=json.loads(dest.read_bytes())
        for k,v in out['rows'].items():np.testing.assert_allclose(v,ref['rows'][k],rtol=2e-8,atol=1e-11)
if __name__=='__main__':run()
