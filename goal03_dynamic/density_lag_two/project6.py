"""Fourth insertion: incoming sixth order to ranks 2..5, exact momenta before norms."""
from sixgram2 import *
from through import signed,force
from math import comb
def write_six(P,folder,s):
    Z=P.result()
    with (folder/('norm6_'+s+'.json')).open('x')as fp:json.dump(Z,fp,separators=(',',':'))
    print(s,'time norm',Z['exact_screen'],Z['previous'],flush=True)
def directions(P,Z):
    L=P.time.transpose(0,2,1)
    V=np.asarray(Z['gram'])
    d,R=np.linalg.eigh((V+V.T)/2)
    r=max(1,int((d>d[-1]*2.e-15).sum()))
    B=np.ascontiguousarray(R[:,-r:].T)
    T=L@B.T
    gap=(T@B)-L
    print('rank',r,'of',len(d),'retained',d[-r]/d[-1],flush=True)
    return B,T,gap
def drive(dll,ops,P,folder,s):
    tag=folder/('low6_'+s+'.npz')
    if tag.exists():return
    Z=json.loads((folder/('norm6_'+s+'.json')).read_bytes())
    B,T,gap=directions(P,Z)
    F=force();squares=np.zeros((2,len(B),len(B)))
    E=P.E
    output=Fold(dll,E,ops,(),len(B),280000)
    err=np.zeros(len(B[0]))
    for ids,k,w,X in P.blocks():
        H=np.empty(len(ids),hdtype)
        words=digest(ids,6)
        H['n']=6;H['h'][:,:6]=words;H['h'][:,6]=255
        U=np.empty((len(ids),len(B)))
        for i in np.unique(k):
            j=k==i;A=X[j];U[j]=A@T[i]
            err+=w[j]@((A@gap[i])**2)
        for r in (2,3):
            scale=comb(5+r,r)*w*(F[r,words]*q[words]/1000.).sum(axis=1)
            squares[r-2]+=U.T@(scale[:,None]*U)
        output.put(H,U)
    key,Y=output.get()
    assert np.all(key%4==0)
    print('D4',s,output.emitted,len(key),np.sqrt(err.sum()),flush=True)
    with tag.open('xb')as fp:np.savez(fp,ids=key>>2,Y=Y,B=B,raised=squares,err=err,visits=output.emitted)
def drive_lower(dll,ops,folder,E):
    s=code(E)
    p=folder/('lower5_'+s+'.npz')
    if p.exists():return
    ids,X,names,refs=signed(folder,E)
    U=np.zeros(len(ids),dtype=hdtype)
    rows=digest(ids,5)
    n,freq,w=metrics(ids,E[0],E[1:])
    U['n']=n
    for j in range(1,6):U['h'][n==j,:j]=rows[n==j,-j:]
    R=np.linalg.qr(X*np.sqrt(w[:,None]),mode='r')
    _,d,V=np.linalg.svd(R,full_matrices=False)
    rank=min(len(d),int((d>d[0]*1.e-13).sum())+1)
    B=V[:rank]
    Y=np.ascontiguousarray(X@B.T)
    del X
    out=Fold(dll,E,ops,(),rank,len(ids)+10000)
    out.put(U,Y)
    key,Z=out.get()
    assert (key%4==0).all()
    with p.open('xb')as fp:np.savez(fp,ids=key>>2,Y=Z,B=B)
def merge(folder,E):
    s=code(E)
    z=np.load(folder/('low6_'+s+'.npz'))
    a=np.load(folder/('lower5_'+s+'.npz'))
    x=a['ids'];y=z['ids']
    keys=np.union1d(x,y)
    n,freq,w=metrics(keys,E[0],E[1:])
    Y=np.zeros((len(keys),z['B'].shape[0]))
    X=np.zeros((len(keys),a['B'].shape[0]))
    Y[np.searchsorted(keys,y)]=z['Y']
    X[np.searchsorted(keys,x)]=a['Y']
    Z0=json.loads((folder/('norm6_'+s+'.json')).read_bytes())
    old=json.loads((pairhome/'through.json').read_bytes())['blocks'][s]
    assert [l.replace('-','/')for l in old['labels']]==Z0['labels']
    U=np.hstack([X,Y]);B=np.vstack([a['B'],z['B']])
    prev=np.zeros_like(old['post'])
    added=np.zeros_like(prev)
    total=np.zeros_like(prev)
    def energy(h,G):return np.einsum('it,ij,jt->t',h,G,h)
    for j in range(1,6):
        t=n==j
        G=U[t].T@(w[t,None]*U[t])
        i=X.shape[1]
        prev[j]=energy(B[:i],G[:i,:i])
        added[j]=energy(B[i:],G[i:,i:])
        total[j]=energy(B,G)
    np.testing.assert_allclose(prev,old['post'],rtol=1e-7,atol=1e-16)
    upper=np.maximum(0.,np.stack([energy(z['B'],g)for g in z['raised']]))
    return dict(visits=int(z['visits']),rows=len(y),time_rank=len(z['B']),residual_norm=float(np.sqrt(z['err'].sum())),
        earlier=prev.tolist(),new=added.tolist(),combined=total.tolist(),upper7_8=upper.tolist())
def run(folder,args):
    allgroups={code(E):E for E in groups() if len(E)==2}
    ops=raw()
    with engine()as dll:
        for s in args or ['dc','ac','dd','da']:
            E=allgroups[s]
            P=Pairs6(E,folder)
            if not (folder/('norm6_'+s+'.json')).exists():write_six(P,folder,s)
            drive(dll,ops,P,folder,s)
            del P
            drive_lower(dll,ops,folder,E)
            result=merge(folder,E)
            p=folder/('merged6_'+s+'.json')
            if not p.exists():
                with p.open('x')as fp:json.dump(result,fp,separators=(',',':'))
            else:assert json.loads(p.read_bytes())==result
            print('ready',s,flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2:])
