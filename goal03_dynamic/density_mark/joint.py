"""Pilot only: joint weighted current with centred T, conditional Y moments."""
from band import *
charge=read('density_multiplier_t/inputs.json')
field=[charge['moments'][str(tuple(sorted(map(abs,k))))]for k in root]
J=float(read('density_current_check/checked.json')['price']['joint_weighted'])
@cache
def bids(i,s,k):
    a=field[root.index(i)]
    P=[];C=[];I=[]
    for j,options in enumerate([[(.5,1)],[(.25,1)],[(.5-1/t,float(a[str(t)]))for t in range(4,25,2)]]):
        for x,v in options:
            for l in (range(16,113,8) if s else [16]):
                p=1/(x-len(s)/l)
                if p>8:continue
                P.append(p);C.append(v*shift(i,s,k,x,l));I.append(j)
    return np.array(P),np.array(C),np.array(I)
@cache
def fourth():
    G=np.zeros((9,9,17))
    for i in range(1,9):
        for j in range(1,9):
            for l in range(min(i,j)+1):
                d=i+j-2*l
                G[i,j,d]=comb(i,l)*comb(j,l)*factorial(l)*np.sqrt(factorial(d)/factorial(i)/factorial(j))/2
    return G
def conditional(gr,ng):
    L,w=hermite(ng)
    Y=np.einsum('dnijt,ki,kj->dnkt',gr,L,L,optimize=True)
    U=np.sum(np.sqrt(np.maximum(Y,0.)),axis=0)
    assert not np.any(U[0])
    return U,w
def exact4(U):
    A=U.reshape(9,-1).T
    i,j=np.triu_indices(9)
    H=(A[:,i]*A[:,j])@(fourth()[i,j]*(2-(i==j))[:,None])
    return (8/3*np.sum(H*H,axis=1)).reshape(U.shape[1:])**.25
def cost(N,key,gr,ng=24):
    U,w=conditional(gr,ng)
    P,C,I=bids(*key)
    F=((P[:,None]-1)**np.arange(9))@(U.reshape(9,-1)**2)
    Y=F.reshape(len(P),ng,N.n)
    base=((np.einsum('pnt,n->pt',Y**(P[:,None,None]*.5),w)**(1/P[:,None]))@N.w)*C
    fees=[]
    for g in range(3):
        nlist=np.flatnonzero(I==g)
        j=nlist[np.argmin(base[nlist])]
        p=P[j]
        if p==2:
            fees.append(float(base[j]));continue
        if p>=4:
            Y=exact4(U*((p-1)/3)**(np.arange(9)[:,None,None]*.5))
        else:
            t=2-4/p
            a=(np.sum(U**2*3**(t*np.arange(9)[:,None,None]),axis=0))**.5
            b=exact4(U*3**((t-1)*np.arange(9)[:,None,None]*.5))
            Y=a**(1-t)*b**t
        fees.append(float(min(base[j],C[j]*((w@(Y**p))**(1/p))@N.w)))
    return fees
def account(t):
    L=np.asarray([sum([np.array(v)for k,v in t.items()if k[0]==b],np.zeros(3))for b in 'acd']).T
    d=np.array([6,24,12]);k=np.array([9,45,18]);xi=4*k/(k+m)**2
    A,T,G=L
    total=[(J*sum(A*A/d/xi))**.5,.5*float(charge['tau'])*sum((A*A+sig*T*T)/d)**.5,
           .5*(sum(a*float(y['2'])for a,y in zip(A,field))+sig*sum(G))]
    return dict(units=L.tolist(),costs=total,total=sum(total))
def diagnostic2(P,sel=variants,verbose=True):
    v=defaultdict(dict)
    W=spectra()
    groups=defaultdict(list)
    for key,G in P.G.items():
        i,s,k=key
        groups[i,tuple(x for x,r in s)].append((key,G))
    for (i,e),H in groups.items():
        X=sorted(set(x for key,G in H for x in G))
        for key,t,B in grams(H,X,stab((i,)+e),W,sel):
            v[t][shape_name(*key)]=cost(P.N,key,B)
        if verbose:print(abc[i]+''.join(abc[y]for y in e),len(H),len(X),account(v['all'])['total'],flush=True)
    return {t:account(u)for t,u in v.items()}
if __name__=='__main__':
    N=Nodes(10)
    P=Propagate(N).all(inputs(N))
    print(json.dumps(diagnostic2(P),indent=1))
