"""Joint deterministic constraints for 625 count patterns, without sampling."""
from quota import *
from exact import weights
from scipy.linalg import null_space
nc=np.array(list(product(range(5),repeat=4)))
rej=4-nc
count=rej.sum(1)
def make():
    prob,t=clock(.94)
    omega=np.prod([A[k[i],t[i]] for i in range(4)],0)
    No=np.zeros((625,186,51))
    tri=defaultdict(lambda:np.zeros((625,186)))
    def odd(x):
        return x[:,:186]-x[:,186:]
    for i in range(4):
        z=R[k[i],t[i]]*(omega/A[k[i],t[i]])[:,:,None]
        u=17*min(i,2)
        No[:,:,u:u+17]+=odd(z)
        for j in range(4):
            if i==j:continue
            m=X[i]+X[j]
            b=wave(m)
            if b>9:continue
            rem=np.delete(X,[i,j],axis=0)
            key=tuple(sorted([b,*(wave(x) for x in rem)]))
            y=D[k[j],t[j]]/A[k[j],t[j]][:,:,None]
            tri[key]+=18*int(X[j]@m)*odd((z*y)@A[b])
    C={i:np.eye(186)[:,17*i:17*i+17] for i in (0,1,2)}
    C.update({key:np.eye(186)[:,51+i] for i,key in enumerate(tri)})
    transform=np.hstack(list(wick(C).values()))[:51+len(tri)]
    scale=np.sqrt(2*v[1]*v[5]*v[2]**2/24)
    G=np.empty((625,186,1+transform.shape[1]))
    G[:,:,0]=.163*scale*odd(omega)
    for j in range(625):
        H=np.column_stack([No[j]]+[x[j] for x in tri.values()])
        G[j,:,1:]=.305*(H@transform)
    return G,response(None,t),prob

def majorant(val):
    # E rejection <=.067 per step, pair probabilities <=.008767.
    ref=val[-1]
    ix=np.array([500,100,20,4])//4
    delta=val[624-ix]-ref
    high=np.max((val-ref-rej@delta)[count>=2]/(count*(count-1)/2)[count>=2])
    return ref+4*.067*np.maximum(delta,0.).sum()+120*.008767*max(high,0.)

def show(w,G,S,prob):
    signal=S@w
    cost=(w@G)**2
    c1=np.sqrt(majorant(cost[:,0]))
    c2=np.sqrt(majorant(cost[:,1:].sum(1)))
    s=-majorant(-signal)
    print(' '.join('%.5g'%x for x in (prob@signal,s,c1,c2,(c1+c2)/s,np.sum(abs(w)))))
def run():
    G,S,prob=make()
    old=np.array(list(map(float,weights('steady.txt'))))
    print('iid, worst direct lower, even/odd budget upper, fraction, L1')
    show(old,G,S,prob)
    assert abs(prob@(S@old)-5.49e-7)<1e-8
    L=np.linalg.cholesky(covariance(.94,np.full(10,.001)))
    P=solve_triangular(L.T,null_space(solve_triangular(L,operator(.94),lower=True).T,rcond=1e-10))
    y=P.T@(prob@S)
    mass=1/(count+1)**2
    X=G.transpose(0,2,1)@P
    X*=mass[:,None,None]
    T=np.linalg.qr(X.reshape(-1,len(y)),mode='r')
    _,s,Rt=np.linalg.svd(T,full_matrices=False)
    for l in range(4,10):
        v0=Rt.T@((Rt@y)/(1+(s*10**l)**2))
        w=P@v0/np.linalg.norm(v0)
        print('level',l,end=' ')
        show(w,G,S,prob)
    print('stored after exact projection')
    fixed=np.array(list(map(float,weights('joint.txt'))))
    show(fixed,G,S,prob)
    print('startup terms under iid .94')
    print(np.linalg.norm(np.einsum('a,b,abc->c',prob,fixed,G)))
if __name__=='__main__':run()
