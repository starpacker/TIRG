"""Direct D4 post-cut estimates on the complete first five pre-cut projections."""
from pair import *
from budget import force
from math import comb
def signed(folder,E):
    parts=[]
    files=sorted(p for p in folder.glob('*_'+code(E)+'.npz') if p.stem.count('_')==1 and set(p.stem.split('_')[0])<=set('acd'))
    assert len(files)==(2 if code(E)in ('dd','da')else 1)
    for p in files:
        with np.load(p)as table:
            parts.append((p,table['ids'],table['stats']))
    ids=np.unique(np.concatenate([h for p,h,t in parts]))
    names=None;rank={}
    for p,h,t in parts:
        with np.load(p)as d:
            tag=sorted(set(d.files)-{'ids','stats'})
            if names is None:
                names=tag
                X=np.zeros((len(ids),len(tag)*10))
            assert names==tag
            ix=np.searchsorted(ids,h)
            for j,name in enumerate(tag):X[ix,j*10:(j+1)*10]+=d[name]
            rank[p.stem]=t.tolist()
    return ids,X,names,rank
def group(folder,E,dll,ops):
    ids,X,names,rank=signed(folder,E)
    n,l,w=metrics(ids,E[0],E[1:])
    T=digest(ids,5)
    N=f.Nodes(10)
    source=np.stack([w*(n==j)for j in range(6)])@(X*X)
    old=json.loads((top/'scale.json').read_bytes())[code(E)]['norms']
    err=max(abs(np.sqrt(source[4,10*j:10*(j+1)])@N.w-old[k])for j,k in enumerate(names))
    assert err<1e-9,(code(E),err)
    print(code(E),'r4 delta',err,'count',len(ids),file=sys.stderr,flush=True)
    K=force()
    high=np.zeros((2,X.shape[1]))
    for r,b in [(4,3),(5,2),(5,3)]:
        active=n==r
        J=T[active,-r:]
        d=w[active]*(K[b,J]*q[J]/1000.).sum(axis=1)*comb(r+b-1,b)
        high[b+r-7]+=np.sqrt(d@(X[active]**2))
    H=np.empty(len(T),hdtype)
    H['n']=n
    H['h'][:]=255
    for i in range(1,6):
        A=n==i
        H['h'][A,:i]=T[A,-i:]
    # Collapse only redundant columns via a right factor from a tall-skinny QR.
    # The retained polynomial is defined by the full projection, independent of this screen.
    R=np.linalg.qr(X*np.sqrt(w[:,None]),mode='r')
    _,s,V=np.linalg.svd(R,full_matrices=False)
    size=min(len(s),int((s>s[0]*1e-13).sum()+1))
    B=V[:size]
    Y=np.ascontiguousarray(X@B.T)
    ee=np.sqrt(np.sum(((X-Y@B)**2)*w[:,None])/source.sum())
    assert ee<1e-11
    del X
    G=Fold(dll,E,ops,(),size,len(ids)+10000)
    G.put(H,Y)
    final,values=G.get()
    assert not (final%4).any()
    m,rate,p=metrics(final>>2,E[0],E[1:])
    low=np.zeros_like(source)
    for j in range(1,6):
        ok=m==j
        A=values[ok]
        Q=A.T@(A*p[ok,None])
        low[j]=np.maximum(0.,np.einsum('ik,ij,jk->k',B,Q,B))
    print(code(E),'D4',G.emitted,G.used,size,ee,file=sys.stderr,flush=True)
    return dict(sources=rank,rank4_delta=err,relative_residual=ee,transitions=G.emitted,
        columns=size,rows=G.used,labels=names,pre=source.tolist(),post=low.tolist(),
        up=(high**2).tolist())
def price(data):
    result={}
    for include in [False,True]:
        total={}
        for a,y in data.items():
            X=np.asarray(y['post'])
            if include:X=np.vstack((X,y['up']))
            for j,name in enumerate(y['labels']):
                tag=name.replace('-','/')
                total[tag]=direct(*key(tag),X[:,10*j:10*(j+1)]).tolist()
        result['all'if include else 'projected']=dict(total=aggregate(total,lambda t:True),
            layers={a:aggregate(total,lambda t:t.split('/')[0][2]=='0'if a=='coincident'else t.split('/')[0][2]!='0') for a in ['coincident','interior']},rows=total)
    return result
def collect(folder):
    ops=raw()
    with engine()as dll:
        data={code(E):group(folder,E,dll,ops)for E in groups()if len(E)==2}
    return data
if __name__=='__main__':
    if len(sys.argv)>1:data=collect(Path(sys.argv[1]))
    else:data=json.loads((pairhome/'through.json').read_bytes())['blocks']
    print(json.dumps(dict(blocks=data,prices=price(data)),indent=1))
