"""Optimize pilot decomposition. No inferential use of output."""
from pilot import *
def params(c1=-.115,rate=.975):
    U=rate*(tri+2.67)
    V=U.sum()-U-h*pair(U,U)
    a,b=1-h*U,1-h*V
    T=a**4-b**4
    c=np.array([c1,(.92*T[2]-c1*T[0])/T[1],-.92])
    return a,b,c,U,V
def store_moments(raw,rate=.975,c1=-.115):
    w,X,z=raw
    w=w/w.sum()
    a,b,c,U,V=params(c1,rate)
    D=z[:,:,:,0].copy()
    G=z[:,:,:,1].copy()
    for i in (0,2):
        D[:,:,i]+=U*X[:,None]
        G[:,:,i]+=V*pair(X,X)[:,None]
    # z = points x copies x 3 x 2 x 24 x 3
    def inner(A):
        return (A[:,0]*A[:,1].conj()).real
    def scale(Y):
        p=inner(Y).mean(-2)
        two=np.sqrt(w@p.reshape(len(w),-1)).reshape(p.shape[1:])
        four=(w@((abs(Y[:,0])**2).mean(-2)*(abs(Y[:,1])**2).mean(-2)).reshape(len(w),-1)).reshape(p.shape[1:])**.25
        return two,four
    def gradient(A,B):
        basis=np.zeros(A.shape[:3]+(123,),complex)
        Y=two(X[:,None,None],A)-B
        for i in range(3):
            for j,r in enumerate(index[:,i]):basis[:,:,:,r]+=Y[:,:,:,j,i]/len(index)
        return basis
    f=[];g=[]
    price=np.zeros(2)
    for j in range(4):
        f0=np.sum((D*pair(X,X)[:,None,None]*(c*a**(3-j)*b**j)-G*X[:,None,None]*(c*b**(3-j)*a**j)).real.mean(-2),-1)
        f.append(f0)
        for r in range(j):
            C,E=c*a**(3-j)*b**r,c*b**(3-j)*a**r
            A=D*C;B=G*E
            Y=gradient(A,B)
            Y2=(abs(Y)**2).sum(-1)
            n2=np.sqrt(w@inner(Y).sum(-1))
            n4=(w@(Y2[:,0]*Y2[:,1]))**.25
            Q2=2*(inner(A)).mean(-2).sum(-1)/24
            t2=np.sqrt(w@Q2)
            t4=(w@((Q2)**2))**.25
            g.append([j,r,*n2[:2],*n4[:2],*t2[:2],*t4[:2]])
    D2,D4=scale(D);G2,G4=scale(G)
    f=np.stack(f,-1)
    T0=(pair(X,X)*X).real.mean(1)[:,0]
    m=w@f[:,:,1].mean(1)
    s=np.sqrt(w@inner(f[:,:,1])-m**2)
    t=np.sqrt(w@inner(f[:,:,0]))
    out=dict(D2=D2,G2=G2,D4=D4,G4=G4,g=np.array(g),mu=m,sd=s,rms=t,c=c,a=a,b=b)
    return out
def price(data,wu=.289,wv=.535):
    c,a,b=(data[k] for k in ('c','a','b'))
    D2,D4,G2,G4=(data[k] for k in ('D2','D4','G2','G4'))
    print('c',c,'D',D2.round(4),D4.round(4),'G',G2.round(4),G4.round(4))
    print('f',(data['mu']*1000).round(5),(data['sd']*1000).round(5),(data['rms']*1000).round(5))
    main=data['mu'].mean()-wu*data['sd'].mean()-wv*data['rms'].mean()
    correction=0.
    mart=np.zeros((3,2))
    print(data['g'].round(5))
    for j,r,*n in data['g']:
        C,E=abs(c)*a**(3-j)*b**r,abs(c)*b**(3-j)*a**r
        n2,n4,t2,t4=np.reshape(n,(4,2))
        bb=C@(D2[1]*G2[2])+E@(D2[2]*G2[1])
        rr=(D4*G4[2])@C+(G4*D4[2])@E
        correction+=h*(bb+wu*rr[1]+wv*rr[0])/4
        lag=j-r-1
        # provisional envelopes, pending proof
        y=n2+lag*.056*t2
        f4=n4+lag*.085*t4
        diff=.001*42*t4
        mart[int(r)]+=np.sqrt(.002*(y+diff)**2+2e-6*t2**2+1e-6*(20*f4)**2)
    cost=np.linalg.norm(mart,axis=0)@np.array([wv,wu])/8
    print('main, reverse deterministic, reverse stochastic, available',main,correction,cost,main-correction-cost)
if __name__=='__main__':
    seed=np.random.default_rng(3141166)
    def make():
        x=aux(seed,64)/np.sqrt(q)
        c=center(x)
        z=np.stack([obs(x,(1-h*q)*x+np.sqrt(2*h)*aux(seed,64),c) for i in range(2)],1)
        return c[-1],x[:,index],z
    raw=tuple(np.concatenate(Y) for Y in zip(*(make() for _ in range(int(sys.argv[1])))))
    d=store_moments(raw,rate=.975,c1=-.115)
    price(d)
    price(d,.22,.41)
    np.savez(Path(__file__).with_name('pilot.npz'),**d)
