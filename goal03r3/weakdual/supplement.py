"""Optional second-direction upper test. See supplement.md, fixed before inspection."""
from longrun import *
from decimal import Decimal as DD,localcontext
from functools import lru_cache
from scipy.special import ndtr,ndtri,betaincinv
from math import ceil

seed2=22303417803770935200146831
ncols=4*len(grids)
def name(j,new):return ROOT/(('supp_%03d.npz' if new else 'tail_%03d.npz')%j)
@lru_cache(None)
def copies(b):
    with localcontext() as c:
        c.prec=70
        u=4*(DD(float(b))**2).exp()
        assert abs(u-u.to_integral_value())>DD('1e-50')
        return 1+ceil(u)

def owner(top,bmax):
    """Priority heuristic only. All actual prices are recomputed independently."""
    y=top[:,:ncols].reshape(len(ranks),2,2,-1)
    t,b=grids.T
    p=betaincinv(ranks[:,None],N+1-ranks[:,None],1-np.exp(-18))
    P=ndtr(ndtri(p*np.exp(b*b)/.908)-t)
    # Approximate the likelihood-transport cost solely to schedule the work.
    P1=np.minimum(1,P*np.where(P>1e-8,3,np.where(P>1e-11,7,np.where(P>1e-14,35,200))))
    probs=np.stack((P,P1),1)
    score=np.zeros_like(y)
    for j in [0,1]:
        # Price contribution of each new extreme, repeated with candidate neighbors.
        for per in [0,1,2]:
            for rk in [1,2,4]:
                rows=y[:rk,:,j].copy()
                if per<2:rows[:,1-per]=np.inf
                V=rows.ravel();pi=probs[:rk].ravel()
                order=np.argsort(V)
                best=np.minimum.accumulate(pi[order]);prev=np.r_[1.,best[:-1]]
                delta=(prev-best)*np.where(np.isfinite(V[order]),V[order],0.)
                active=(prev>best)&(V[order]>0)&np.isfinite(V[order])&(pi[order]<1e-4)&(pi[order]>1e-18)
                ix,kind,k=np.unravel_index(order[active],rows.shape)
                factor=np.where(b[k]<=bmax,1.,0.)
                score[ix,kind,j,k]+=factor*delta[active]*(2 if per==2 else 1)*(1+2*j)
    return score.reshape(len(ranks),ncols)
def gather(complete=True):
    values=[];ids=[];sha=[]
    for j in range(SIZE):
        old=name(j,False)
        new=name(j,True)
        if not old.exists():
            if complete:raise FileNotFoundError(str(old))
            continue
        use=new.exists()
        with np.load(new if use else old) as z:
            assert z['j']==j and z['top'].shape==(ranks[-1],cols)
            values.append(z['top'])
            ids.extend([j if not use else -1]*ranks[-1])
            sha.append(str(z['sha']))
    return np.vstack(values),np.array(ids),sha
def ranking(bmax,complete=False):
    data,ids,_=gather(complete)
    index=np.argpartition(-data,128,axis=0)[:128]
    part=np.take_along_axis(data,index,0)
    order=np.argsort(-part,axis=0)
    keys=np.take_along_axis(index,order[ranks-1],axis=0)
    top=np.take_along_axis(data,keys,axis=0)
    score=owner(top,bmax)
    # Charge an obstructing rank also to higher observed rows.
    blocks=ids[keys[:,:ncols]]
    s=np.zeros((SIZE,ncols))
    for k in range(len(ranks)):
        for l in range(k+1):
            hit=blocks[l]>=0
            ix=np.flatnonzero(hit)
            s[blocks[l,ix],ix]+=score[k,ix]/(k+1)
    return s,top
def recover(j,fn):
    """Recover top centers without retaining all terms in every prior checkpoint."""
    tic=time.time()
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed,j])))
    X=np.empty((BLOCK,123),complex);Y=np.empty_like(X)
    out=np.empty((BLOCK,cols))
    h=sha256()
    for k in range(0,BLOCK,128):
        d=inputs(rng,128)
        co,meta=fn(*d)
        result=evalgrid(co,meta,norm(d[0]))
        h.update(np.ascontiguousarray(result))
        X[k:k+128],Y[k:k+128]=d[:2]
        out[k:k+128]=result
    with np.load(name(j,False)) as old:
        assert h.hexdigest()==str(old['sha']),'replay mismatch'
    print('recovered',j,'sec',time.time()-tic,flush=True)
    return X,Y,out

def recheck(fn,x,y,j,row,bmax,A):
    rng=np.random.Generator(np.random.PCG64DXSM(np.random.SeedSequence([seed2,j,row])))
    B=np.tile(grids[:,1],4)
    unique=sorted(set(B[B<=bmax]))
    count=copies(float(unique[-1]))
    n=(count+3)//4*4
    X=np.tile(x,(128,1));Y=np.tile(y,(128,1))
    results=[]
    h=sha256()
    for k in range(0,n,128):
        r=min(128,n-k)
        dx=np.empty((r,123),complex);dy=np.empty_like(dx)
        for t in range(0,r,4):
            dx[t:t+4]=dirs(rng,4)/np.sqrt(q)
            dy[t:t+4]=dx[t:t+4]*a+np.sqrt(v)*dirs(rng,4)
        co,meta=fn(X[:r],Y[:r],dx,dy)
        res=evalgrid(co,meta,norm(X[:r]))
        assert np.isfinite(res).all() and res.min()>=0
        h.update(np.ascontiguousarray(res))
        results.append(res[:,:ncols])
    out=np.vstack(results)
    z=A[:ncols].copy()
    for b in unique:
        take=B==b
        sub=out[:copies(float(b)),take]
        upper=np.partition(sub,-2,axis=0)[-2]
        z[take]=np.minimum(z[take],upper)
    return z,h.hexdigest()
def replace_one(fn,j,s,top,bmax,limit):
    x,y,U=recover(j,fn)
    scale=np.maximum(1e-20,top[0,:ncols])
    rowval=np.zeros(BLOCK)
    for k in np.flatnonzero(s):
        v=U[:,k]/scale[k]
        rowval+=s[k]*v**3
    rows=np.argsort(-rowval)[:limit]
    rows=rows[rowval[rows]>0]
    detail=[]
    for row in rows:
        z,sha=recheck(fn,x[row],y[row],int(j),int(row),bmax,U[row])
        detail.append(sha)
        assert np.all(z<=U[row,:ncols])
        U[row,:ncols]=z
    h=sha256(np.ascontiguousarray(U)).hexdigest()
    upper=np.sort(np.partition(U,-ranks[-1],axis=0)[-ranks[-1]:],axis=0)
    with np.load(name(j,False)) as f:assert np.all(upper<=f['top'])
    out=name(j,True)
    assert not out.exists()
    tpath=out.with_suffix('.tmp.npz')
    np.savez_compressed(tpath,top=upper,j=j,sha=h,rows=rows,bmax=bmax,directions=detail)
    tpath.replace(out)
    print('supplement',j,'bmax',bmax,'rows',len(rows),'time',time.strftime('%H:%M:%S'),flush=True)

def merge_supp():
    data,_,sha=gather(True)
    top=np.sort(data,axis=0)[-ranks]
    with np.load(here/'upper.npz') as z:assert np.all(top<=z['top'])
    np.savez_compressed(here/'supplement.npz',top=top,sha=sha)
def runextra(nblocks,bmax,nrows):
    tmp,fn=prepare(simd=True)
    for _ in range(nblocks):
        s,top=ranking(bmax,True)
        totals=s.sum(1)
        j=int(totals.argmax())
        if not totals[j]:break
        replace_one(fn,j,s[j],top,bmax,nrows)
    close(tmp,fn)
    merge_supp()
if __name__=='__main__':
    if sys.argv[1]=='merge':merge_supp()
    if sys.argv[1]=='formal':runextra(int(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]))
    if sys.argv[1]=='priorities':
        s,_=ranking(float(sys.argv[2]));v=s.sum(1)
        print([(int(i),float(v[i])) for i in np.argsort(-v)[:15]])
