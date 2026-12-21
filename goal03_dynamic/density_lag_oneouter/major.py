"""Monotone kinetic cumulative constraints on the angular density over the newborn energies."""
from caps import *
def pos(H,A):
    r=root(H)
    g=r.swapaxes(-2,-1)@A@r
    return np.maximum(0.,np.linalg.eigvalsh((g+g.swapaxes(-1,-2))*.5)).sum(axis=-1)
def trace(H,A):return np.einsum('...ij,...ji->...',H,A,optimize=True)
def major(W,V,U,G,hi,s,l):
    # V is (kinetic,30,r), with the kino value representing K_I+K_J.
    A=V.swapaxes(1,2)@W@V
    dA=np.diff(A,axis=0)
    init=trace(G,A[0])
    if len(dA)==0:return init
    r=np.cumsum(U[::-1],axis=0)[::-1][1:]
    y=np.cumsum(U,axis=0)[:-1]
    diff=trace(G[None,...],dA[:,None])
    base=pos(G[None,...],dA[:,None])
    left=pos(y,-dA)[:,None]*hi+diff
    right=pos(r,dA)[:,None]*hi
    val=init+np.minimum(base,np.minimum(left,right)).sum(axis=0)
    val[-1]=trace(U,A).sum()
    assert min(val)>-1e-12
    return np.maximum(val,0)
def pieces(ang,rh,s,tag):
    U,Z,L,labels,hi,verify=actual(ang,rh,s,tag)
    rows=[]
    for j in (1,2,3,4,6):
        m,d=branch[j]
        a=L[labels[:,0]==m]
        for k,H in enumerate(Z[j]):
            if not H.any():continue
            kin=np.flatnonzero(np.linalg.norm(U[j,k],axis=(1,2))>0)
            if not len(kin):continue
            assert all((k+v)%2==(1 if s=='a'else 0)and k+v>=1 for v in kin)
            rows.append((j,k,a[k+kin-1],U[j,k,kin],H.transpose(2,0,1),hi,s,k+kin))
    return rows,verify
def scale(m):
    return np.array([sqrt(factorial(m)*factorial(m-a+b))/factorial(m-a)if a else 1. for a,b in hooks])
def charge_bounds(parts,op,W):
    out={}
    for tag,x in parts.items():
        M=np.zeros((8,8))
        for j,k,*r in x:
            m=branch[j][0]
            M[j]+=major(W,*r)*scale(m)**2
        out[tag]=bill(np.sqrt(M),op).sum(axis=1)
    return out
def routine(ang,rh):
    old=json.loads((own/'baseline.json').read_bytes())['data']
    tab={}
    for s in 'ad':
        G,op=main_terms(ang,s)
        T=old[s];W=np.array(T['W'])*T['test']['factor']
        parts={};verify={}
        for tag in G:
            parts[tag],verify[tag]=pieces(ang,rh,s,tag)
        rows=charge_bounds(parts,op,W)
        v=np.linalg.norm(sum(rows.values()))+T['extra']
        print(s,v,T['price'],flush=True)
        tab[s]=dict(price=v,blocks={k:y.tolist()for k,y in rows.items()},extra=T['extra'],compare=verify)
    result=rebill(tab)
    print(result)
    return dict(budgets=result,data=tab)
if __name__=='__main__':
    info=routine(Path(sys.argv[1]),Path(sys.argv[2]))
    if '--store'in sys.argv:
        with (own/'capcheck.json').open('x')as g:json.dump(info,g,indent=1);g.write('\n')
