"""All post-propagation OU-closed terminal degrees. Keep the initial and final D4 truncations."""
from one_more import *
from itertools import product
def shares(E):
    reps={}
    for r in f.stab((active(E),)):
        inv=np.argsort(sym[r])
        reps.setdefault(tuple(inv[idx[k]]for k in E),r)
    return list(reps.values())
def schedules_by_mark(E,timer,lam,marker,legs):
    rates,inv=np.unique(lam,return_inverse=True)
    weights=np.zeros((len(rates),len(timer.x)))
    for early,T,b,w in schedules(E):
        for j,(i,r)in enumerate(early):
            if i!=marker:continue
            rem=early[:j]+early[j+1:]
            assert len(rem)==2
            weights+=factors(E,timer,early,T,b,w,False,None)
            if b>0 and r==0:
                delta=sum(z.q(t)*(1-2*legs[a])for a,(t,s)in enumerate(rem)if s==b)
                slope=f.h*sum(f.q(u)for u,r0 in early if not r0)
                pad=f.h*(rates+delta)/1000
                assert min(rates+delta)>0
                row=1e6/f.h*w*np.exp(-b*slope)*int_exp(pad-slope,b)
                weights+=np.outer(row,timer.interp(np.array([T-b]))[0])
    return weights[inv]
def reorient(E,i,H,mask,s):
    legs=list(E);legs.remove(i)
    x=np.where(H<0,0,sym[s][H].astype(int)+1)
    q0=np.ones(len(H))
    for k,g in enumerate(legs):
        b=idx[g]
        if mask[k]:
            hit=x==123-b
            q0*=iv[b]*hit.sum(axis=1)
            x[np.flatnonzero(hit.any(axis=1)),np.argmax(hit[hit.any(axis=1)],axis=1)]=0
        else:
            x=np.column_stack([x,np.full(len(H),b+1)])
    hits=np.flatnonzero(q0>0)
    return hits,x[hits],q0[hits]
def packed(i,J):
    # Padded on the left. Strip zeros only after lexicographic orbit selection.
    key=np.full(len(J),2**62,np.uint64)
    for r in f.stab((i,)):
        K=np.sort(np.r_[0,sym[r].astype(np.uint64)+1].astype(np.uint64)[J],axis=1)
        val=np.zeros(len(J),np.uint64)
        for t in K.T:val=128*val+t
        key=np.minimum(key,val)
    return key
def compute(E,V,H,N):
    rep=shares(E)
    result={}
    for i in sorted(set(E)):
        bins=[];coefs=[]
        for mask in product([0,1],repeat=2):
            for r in rep:
                hits,X,w=reorient(E,i,H,mask,r)
                if not len(hits):continue
                Lam=np.where(H[hits]>=0,q[H[hits]],0).sum(axis=1)
                alpha=schedules_by_mark(E,N,Lam,i,mask)
                bins.append(packed(i,X))
                coefs.append(np.einsum('ij,ij->i',V[hits],alpha)*w/len(rep))
        keys,inv=np.unique(np.concatenate(bins),return_inverse=True)
        a=np.bincount(inv,weights=np.concatenate(coefs))
        result[i]=(keys,a)
    return result
def gram(i,keys,v):
    H=digest(keys,7)
    valid=H>=0
    dims=valid.sum(axis=1)
    group=sym[list(f.stab((i,)))]
    s0=np.c_[np.zeros(len(group),np.int32),group+1]
    count=np.zeros(len(keys),int)
    for g in s0:count+=np.all(H+1==np.sort(g[H+1],axis=1),axis=1)
    assert np.all(len(group)%count==0)
    w=np.prod(np.where(valid,iv[H],1.),axis=1)
    for t in range(1,7):w*=1+valid[:,t]*(H[:,:t]==H[:,t,None]).sum(axis=1)
    assert np.all((f.ix[H]*valid[:,:,None]).sum(axis=1)==-np.array(i))
    y=v**2*w*count/len(group)
    cost=np.bincount(dims,weights=y,minlength=8)
    return cost
def run_arrive():
    N=Time(18)
    sums=defaultdict(list)
    old=json.loads((local/'arrival.json').read_bytes())
    groups={};matrices=[]
    for E in selected():
        p=np.load(tmp/(code(E)+'_D4.npz'))
        V=N.integrate(p['tag'],p['W'])
        source=compute(E,V,digest(p['tag'],5),N)
        data={}
        for i,(keys,v)in source.items():
            s=gram(i,keys,v)
            a=old['by_group'][code(E)][f.abc[i]]['combined']
            np.testing.assert_allclose(np.sqrt(s[:4]),a,rtol=1e-8,atol=1e-10)
            data[f.abc[i]]=np.sqrt(s).tolist()
            sums[i].append((keys,v))
        groups[code(E)]=data
        print(code(E),data,flush=True)
    total={}
    for i in f.root:
        a,b=zip(*sums[i])
        keys,inv=np.unique(np.concatenate(a),return_inverse=True)
        v=np.bincount(inv,weights=np.concatenate(b))
        s=gram(i,keys,v)
        total[f.abc[i]]=np.sqrt(s).tolist()
        matrices.append(charge(s[:,None],i))
    info=fees(matrices)
    print(total,info,flush=True)
    return dict(group=groups,merged=total,joint=info)
if __name__=='__main__':
    data=run_arrive()
    dst=local/'all_mark.json'
    if '--store'in sys.argv:
        with dst.open('x')as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        ref=json.loads(dst.read_bytes())
        for k,v in data['merged'].items():np.testing.assert_allclose(v,ref['merged'][k],rtol=5e-7,atol=1e-10)
