"""Adjoint dissipation up to a cut plus unitary dilation on the remaining interval."""
from major import *
def retest(W,s,cut):
    d=expansion(s);v=float(np.linalg.eigvalsh(W).min())
    h=.005;top=120;inv=np.linalg.inv(W)
    count=round(top/h)+1
    mx=0
    for j in range(0,count,2400):
        u=transform(np.arange(j,min(count,j+2400))*h)[:,cut:]*d[cut:]
        mx=max(mx,float(((u@inv)*u.conj()).sum(axis=1).real.max()))
    q=d[cut:]**2*weights[cut:]
    err=9*sum(q)*h*h/(8*v)
    series=sum((2*n+1)*(sum(factorial(n+r)/(factorial(n-r)*factorial(r)*top**r)for r in range(n+1)))**2 for n in range(10))
    tail=(2/top)**2*(3-cut//10)*series*max(q)/v
    return dict(minimum=v,mesh=mx,error=err,tail=tail,factor=max(mx+err,tail))
def model(s,op,parts,cut):
    z=[]
    for tag,rows in parts.items():
        M=np.zeros((8,8,30,30))
        for j,k,V,U,G,hi,_,f in rows:
            H=V[len(V)//2]@root(G)
            M[j]+=H@H.swapaxes(-1,-2)
        for j,(m,d)in enumerate(branch):M[j]*=scale(m)[:,None,None]**2
        M=M[:,:,cut:,cut:]
        z.append(M/np.sqrt(np.maximum(1e-40,M.diagonal(axis1=-1,axis2=-2)@weights[cut:]))[:,:,None,None])
    P=sum(z)
    P*=np.maximum(1e-40,P.diagonal(axis1=-1,axis2=-2)@weights[cut:])[:,:,None,None]
    import dilation
    orig=dilation.weights
    try:
        dilation.weights=orig[cut:]
        W=optimize(P,op,transform(np.arange(0,64,.1))[:,cut:]*expansion(s)[cut:])
    finally:dilation.weights=orig
    return W,retest(W,s,cut)
def diss(s,cut,trial):
    P=np.zeros((30,30))
    if cut<30:
        W,fr=trial
        P[cut:,cut:]=np.linalg.inv(W)/fr['factor']
    Z=np.zeros(30);Z[:cut]=1/(weights[:cut]*expansion(s)[:cut]**2)
    return P,np.diag(Z)
def kinetics(s):
    k0=1 if s=='a'else 2
    H=np.zeros((8,8,82))
    for j,(m,d)in enumerate(branch):
        for h,(a,b)in enumerate(hooks):
            # Unresolved affine coefficients cover both (1,1) and (1,0).
            n=m-a+b if a else m-1
            u=np.arange(82)-9*max(1,a)
            Kout=np.maximum(k0,u+(u-k0)%2)
            H[j,h]=.008*(1-.68261479)*(2.974*(n-1)+9*(Kout-k0))
    return H
def dynamic_rows(s,parts,op,precision):
    P,Z=precision
    H=kinetics(s)
    points,inverse=np.unique(H,return_inverse=True)
    ix=inverse.reshape(H.shape)
    W=np.linalg.inv(P[None,:,:]+points[:,None,None]*Z[None,:,:])
    out={}
    for tag,data in parts.items():
        M=np.zeros((8,8))
        for j,k,V,U,G,hi,s,kin in data:
            w=W[ix[j][:,kin].T]
            A=V[:,None,:,:].swapaxes(-1,-2)@w@V[:,None]
            d=np.diff(A,axis=0)
            init=trace(G,A[0])
            if len(d):
                right=np.cumsum(U[::-1],axis=0)[::-1][1:]
                left=np.cumsum(U,axis=0)[:-1]
                common=pos(G[None],d)
                early=pos(left[:,None],-d)*hi+trace(G[None],d)
                late=pos(right[:,None],d)*hi
                init+=np.minimum(common,np.minimum(early,late)).sum(axis=0)
            init[-1]=trace(U,A[:,-1]).sum()
            assert min(init)>-1e-12
            M[j]+=np.maximum(init,0)*scale(branch[j][0])**2
        out[tag]=bill(np.sqrt(M),op).sum(axis=1)
    return out
def evaluate_all(ang,rh):
    prev=json.loads((own/'capcheck.json').read_bytes())
    tab={}
    for s in 'ad':
        by,op=main_terms(ang,s)
        parts={tag:pieces(ang,rh,s,tag)[0]for tag in by}
        gap=prev['data'][s]['extra']
        bank={};candidates={}
        for cut in (0,10,20,30):
            trial=model(s,op,parts,cut)if cut<30 else None
            bank[cut]=diss(s,cut,trial)
            if trial:candidates[cut]=dict(W=trial[0].tolist(),test=trial[1])
        trials={};best=np.inf
        for cut in (10,20,30):
            for t in ((0.,.02,.1,.3) if cut==10 else (.02,.1)):
                p=(1-t)*bank[0][0]+t*bank[cut][0]
                z=t*bank[cut][1]
                r=dynamic_rows(s,parts,op,(p,z))
                value=float(np.linalg.norm(sum(r.values()))+gap)
                print(s,cut,t,value,flush=True)
                trials[str((cut,t))]=value
                if value<best:
                    best=value
                    tab[s]=dict(price=value,extra=gap,blocks={k:v.tolist()for k,v in r.items()},trials=trials,
                                 best=[cut,t],candidates=candidates)
    return dict(data=tab,budgets=rebill(tab))
if __name__=='__main__':
    d=evaluate_all(Path(sys.argv[1]),Path(sys.argv[2]))
    print(d['budgets'])
    if '--store'in sys.argv:
        with (own/'timecuts.json').open('x')as g:json.dump(d,g,separators=(',',':'));g.write('\n')
