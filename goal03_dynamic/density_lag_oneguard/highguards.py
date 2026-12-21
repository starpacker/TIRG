"""Positive controls for the directed angular Grams in the high A1 subspace."""
from protect import *
def envelope(ang,tag):
    # For the one signed 2-birth stream use twice the separate U and V squares.
    with np.load(ang/(tag+'_angular.npz'))as z:
        split=z['G'][1]
        stats=z['stats']
    _,items,pairs=shellmaps()
    out=np.zeros((64,28,8))
    assert split.shape==(len(items),64,16,16)
    assert stats[3]<6.e7
    data=split.diagonal(axis1=-2,axis2=-1)
    assert (data>=0).all()
    for t,p in enumerate(items):
        K=sum(int(x)**2 for x in p)
        for u,mass in pairs[t].items():
            beta=.09*(u-K)-.412
            out[:,u]+=2*mass*(beta**2*data[t,:,:8]+data[t,:,8:])
    return out
def pairguard(H,E,X,dX,Y,dY):
    # E is a common absolute diagonal bound [n,r].
    y=quadratic(H,X,Y)
    S=np.sqrt(E).T
    A=abs(X)@S;B0=abs(Y)@S
    a=dX@S;b=dY@S
    fee=(A*B0*6.e-8 + (A*b+a*B0+a*b)*1.0001).swapaxes(1,2)
    return y,fee
def quad(H,E,X,dX):
    y,e=pairguard(H,E,X,dX,X,dX)
    return np.maximum(0.,y+e)
def increments(H,E,X,dX,Y,dY):
    P,M=X+Y,X-Y
    err=dX+dY+3.e-15*(abs(X)+abs(Y))
    delta,d=pairguard(H,E,M,err,P,err)
    width=np.sqrt(quad(H,E,P,err)*quad(H,E,M,err))
    return (delta+d+width*1.000000000001)*.5,delta,d
def pointguard(T,dT,U,G,hi,F):
    # G axes = hook × rank × rank, U = kinetic × rank × rank, F = kinetic × rank
    E=F.sum(axis=0)[None,:]*(1+2.e-6)
    E0=E*hi[:,None]
    out=quad(G[None],E0,T[:1],dT[:1])[0]
    X,Y=T[1:],T[:-1]
    if len(X):
        dx,dy=dT[1:],dT[:-1]
        R=np.cumsum(U[::-1],axis=0)[::-1][1:,None]
        L=np.cumsum(U,axis=0)[:-1,None]
        center,delta,r= increments(G[None],E0,X,dx,Y,dy)
        right=increments(R,E,X,dx,Y,dy)[0]*hi[:,None]
        left=increments(L,E,Y,dy,X,dx)[0]*hi[:,None]+delta+r
        out+=np.minimum.reduce([center,left,right]).sum(axis=0)
    out[-1]=quad(U[:,None],E,T,dT).sum(axis=0)[0]
    # Account for all final additions (which may have either sign) on the same absolute envelope.
    err=((abs(T)+dT)@np.sqrt(E).T)**2
    out+=2.e-12*hi[:,None]*err.sum(axis=0).T
    return np.maximum(0.,out)
def transfer(ang,rh,s,tag):
    U,Z,L,labels,hi,verify=actual(ang,rh,s,tag)
    hi=hi*(1+3.e-8)
    separate=envelope(ang,tag)
    total=np.zeros((8,8,480))
    for j in (1,2,3,4,6):
        m,d=branch[j]
        Y=L[labels[:,0]==m]
        for k,H in enumerate(Z[j]):
            diag=U[j,k].diagonal(axis1=-2,axis2=-1)
            F=separate[k]if j==6 else diag
            assert F.min()>=0.
            kin=np.flatnonzero(F.max(axis=-1)>0)
            if not len(kin):
                assert not H.any()
                continue
            assert all(1<=k+u<=m*9 and (k+u)%2==(1 if s=='a'else 0)for u in kin)
            A=Y[k+kin-1].reshape(len(kin),3,10,-1)
            T=(B@A).reshape(len(kin),480,8)
            dT=(np.ones_like(B)@abs(A)).reshape(T.shape)*1.01e-10
            values=pointguard(T,dT,U[j,k,kin],H.transpose(2,0,1),hi,F[kin])
            total[j]+=values*scale(m)[:,None]**2
    return total
def contacts0(s):
    tables=json.loads((hereb/'contacts.json').read_bytes())
    total=np.zeros(480)
    for tag in lag.parts(s):
        F=np.asarray(tables[tag])
        # Time Gram rounding can be signed in the low-rank basis. Direct positive
        # envelope is instead evaluated by contact_plus() below.
        total+=np.sqrt(grams(F,B)).sum(axis=0).reshape(-1)
    return total
def contact_plus(rh,tag):
    # Rebuild the direct kinetic, unweighted contact Gram from its density (no moment projection).
    row=np.load(rh/(tag+'.npz'))
    V=tuple(map(int,row['V']))
    N,A,K,P,R=decode(row['K'])
    L=row['L'][:,row['tags'][:,0]==7]
    sel=np.flatnonzero((A==1)&(N+len(V)==7))
    G=row['G'][sel]
    out=np.zeros(480)
    for mask in range(1<<len(V)):
        lost=len(V)-mask.bit_count()
        if lost>=2:continue
        b=1+2*lost
        h=7-len(V);o=h-1+b
        mult=factorial(h)*factorial(o)/factorial(h-1)**2/h
        r=[];c=[];w=[]
        for j,pos in enumerate(sel):
            for shift,v in lag_cost.entry(V,mask,1,b,int(P[pos]),int(R[pos])).items():
                ix=int(K[pos])+shift
                assert 1<=ix<=63
                r.append(ix-1);c.append(j);w.append(v*mult)
        M=sparse.coo_matrix((w,(r,c)),shape=(63,len(sel))).tocsr()
        H=(M@G.reshape(len(sel),-1)).reshape(63,8,8)
        E=H.diagonal(axis1=-2,axis2=-1)*(1+2.e-6)
        S=L[mask].reshape(63,3,10,8)
        T=(B@S).reshape(63,480,8)
        dT=(np.ones_like(B)@abs(S)).reshape(T.shape)*1.01e-10
        v=np.einsum('kti,kij,ktj->kt',T,H,T,optimize=True)
        a=(abs(T)*np.sqrt(E)[:,None,:]).sum(axis=-1)
        y=(dT*np.sqrt(E)[:,None,:]).sum(axis=-1)
        charge=6.e-8*a*a+1.0001*(2*a*y+y*y)
        out+=np.sqrt(np.maximum(v+charge,0.).sum(axis=0))
    return out
def allbounds(ang,rh):
    data={}
    for s in 'ad':
        raw0=contacts0(s)
        contacts1=sum(contact_plus(rh,tag)for tag in lag.parts(s))
        # At the last subcell the old Gram has a small positive cancellation
        # residue even for a vanishing endpoint. Retaining it is conservative.
        assert (contacts1>=raw0-1.e-11).all()
        contacts1=np.maximum(contacts1,raw0)
        out0=ORD[:,7,None]*contacts1[None,:]
        rest=np.zeros_like(out0)
        small=np.zeros((12,10))
        # Constant and linear vertex, including the two-old-leg contraction.
        from fractions import Fraction as Q
        smallcoeff=json.loads((hereg.parent/'density_time_guard/vertex.json').read_bytes())['coeff']
        for m in (7,8,9):
            for k,v in [((1,0),m-1),((1,1),m),((2,0),m-2)]:
                a=k[0]
                small[v,m]=sqrt(float(Q(smallcoeff[str(k)]))*factorial(m)*factorial(v))/factorial(m-a)
        for tag in lag.parts(s):
            A=transfer(ang,rh,s,tag)
            for j in range(480):rest[:,j]+=bill(np.sqrt(A[:,:,j]),small).sum(axis=1)
            print(s,tag,np.max(rest),flush=True)
        data[s]=(out0+rest)*(1+1.e-8)
        old0=np.load(hereb/'angles16.npz')[s].reshape(data[s].shape)
        diff=data[s]-old0
        print('high margin',s,diff.min(),diff.max(),flush=True)
        assert diff.min()>-1.e-8
        data[s]=np.maximum(data[s],old0)
    return data
if __name__=='__main__':
    data=allbounds(Path(sys.argv[1]),Path(sys.argv[2]))
    p=hereg/'guarded.npz'
    if '--store'in sys.argv:
        with p.open('xb')as g:np.savez_compressed(g,**data)
    if p.exists():
        with np.load(p)as z:
            for s,d in data.items():np.testing.assert_allclose(d,z[s],rtol=1.e-7,atol=1.e-10)
    run_guards(data)
