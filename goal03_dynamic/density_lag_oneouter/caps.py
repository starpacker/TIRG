"""Exact total unweighted Gram measures by surviving and newborn kinetic energy."""
from core import *
from record import decode
from fiber import shellmaps
from functools import cache
@cache
def births():
    p=lag.f.ix@np.asarray([1,13,169])
    labels={j:n for n,j in enumerate(p)}
    K=lag.K.astype(int);iv=lag.iv
    pair=np.zeros((2199,19))
    np.add.at(pair,(1099+p[:,None]+p[None,:],K[None,:]+K[:,None]),iv[None,:]*iv[:,None])
    v2=pair[1099+p]*(.09*(np.arange(19)-K[:,None])-.412)**2
    v3=np.zeros((123,28))
    for i,k in enumerate(K):v3[:,k:k+19]+=pair[1099+p-p[i]]*iv[i]/36
    return p,labels,(v2,v3)
def actual(ang,rh,s,tag):
    z=np.load(ang/(tag+'_angular.npz'))
    y=np.load(rh/(tag+'.npz'))
    np.testing.assert_allclose(z['L'],y['L'][-1])
    p,labels,(v2,v3)=births()
    n,a,k,P,N=decode(y['K'])
    V=y['V'].astype('i8')
    h=n+len(V)
    k=k+int(lag.K[V].sum())
    r=y['G'];Z=z['A'];rank=Z.shape[2]
    U=np.zeros((8,64,28,rank,rank))
    for j in (1,2,3,4):
        m,d=branch[j]
        # Survivor word has l=m-d positions and exactly one earlier derivative.
        sel=np.flatnonzero((a==1)&(h==m-d+1))
        x=np.array([labels[l]for l in P[sel]])
        wt=factorial(m)/factorial(m-d)/lag.iv[x]
        for b,v in enumerate(V):wt*=lag.iv[v]*(1+(N[sel]>>(6*b))%8)
        work=np.zeros((64,123,rank,rank))
        np.add.at(work,(k[sel],x),r[sel]*wt[:,None,None])
        U[j,:,:9*d+1]=np.einsum('xt,kxmn->ktmn',v3 if d==3 else v2,work,optimize=True)
    _,items,pairs=shellmaps()
    tab=z['G'][1]
    for t,p0 in enumerate(items):
        g=tab[t]
        for e,wt in pairs[t].items():
            beta=.09*(e-sum(int(u)**2 for u in p0))-.412
            U[6,:,e]+=wt*(beta*beta*g[:,:rank,:rank]+beta*(g[:,:rank,rank:]+g[:,rank:,:rank])+g[:,rank:,rank:])
    report=[]
    for j in (1,2,3,4,6):
        if not Z[j].any():continue
        rel=np.max(abs(U[j].sum(axis=1)-Z[j,:,:,:,-1]))/np.max(abs(Z[j,:,:,:,-1]))
        print(tag,j,rel,flush=True)
        assert rel<1.e-8
        report.append(float(rel))
    return U,Z,z['L'],z['tags'],z['phi'].max(axis=0),report
if __name__=='__main__':
    for s in 'ad':
        for t in lag.parts(s):actual(Path(sys.argv[1]),Path(sys.argv[2]),s,t)
