"""Exact neighboring-pair target and its five-frame image at the Wick reference."""
from interpolate import *
from calibration import design
from quota import wick
from robust import launch_moments

def hidden(p=.94):
    W=np.zeros((186,15))
    labels=[]
    for b,(i,j) in enumerate(np.array(pairs)[keep]):
        x=subset[i]
        y=subset[j,[0,1,3,2]]
        assert not (x&y).any()
        for s,t,w in [(0,2,1),(1,2,-lam[i]),(0,1,-lam[j]),(1,1,lam[i]*lam[j])]:
            W[len(labels),b]=w
            labels.append(np.where(x,s,np.where(y,t,1)))
    a=np.zeros((186,4),int)
    a[:len(labels)]=labels
    n=np.array(list(product((0,1),repeat=2)))
    prob=np.prod(np.where(n,p,1-p),axis=1)
    T=np.column_stack([np.zeros(4,int),n.cumsum(1)])
    return W,prob,T[:,np.vstack([a,2-a])].transpose(2,0,1)
def gram(prob,t,steps):
    score=response(prob,t)
    cols={}
    g=design(prob,t,cols)['harmonic'][:,0]
    A=wick(cols.copy())
    # Leading cubic launch density for the independent-clock Gaussian reference.
    # Directly obtain its pairing by Wick contractions with every output label.
    # Only the four shared cubic orbits need correction.
    from robust import triple_rates
    tri={}
    from calibration import X,k
    from calibration import h,g as drive,v,a,times,wave
    from itertools import permutations
    for key in cols:
        if not isinstance(key,tuple):continue
        lam1,d=triple_rates(key)
        p=.94
        tri[key]=d*(1-(1-p+p*lam1)**steps)/(1-lam1)
    pre=0.
    for key,Q in tri.items():
        m=cols[key].copy()
        for i,j in permutations(range(4),2):
            z=X[i]+X[j]
            b=wave(z)
            if b>9:continue
            sig=tuple(sorted([b,*(wave(x) for x in np.delete(X,[i,j],axis=0))]))
            if sig==key:m+=18*int(X[j]@z)*v[k[j]]*(cols[min(i,2)]@(a[k[j]]*a[b])**times)
        pre=pre+drive*h*m*Q
    return np.column_stack([score,pre,g]),np.hstack([A[3],A[5]])
def map_weights():
    out=layout()
    Y=tensor(out)
    B=np.stack([x for (i,u,v,r),x in out.items() if 0<i+len(r)<=2])
    W=project()
    d=B@W
    val=np.linalg.norm(d,axis=1)
    d=d[val>1e-6]/val[val>1e-6,None]
    U,s,V=np.linalg.svd(d,full_matrices=True)
    assert (s>1e-10).sum()==149
    P=W@V[-15:].T
    R=P@np.linalg.inv(Y@P)
    assert abs(operator(.94,True).T@R).max()<1e-10 and abs(B@R).max()<1e-10
    return R
def compare():
    R=map_weights()
    p,t=clock(.94)
    U,V=gram(p,t,48)
    H,p0,t0=hidden()
    C,D=gram(p0,t0,55)
    result=R.T@U
    target=H.T@C
    assert abs(result[:,2]).max()<1e-10 and abs(target[:,2]).max()<1e-10
    print('direct and prep response, odd RMS and .05 price/signal')
    for y in opt():
        for a,b in [(y@result,y@R.T@V),(y@target,y@H.T@D)]:
            print(a[:2],np.linalg.norm(b),.05*np.linalg.norm(b)/abs(a[:2].sum()))
    return R,result[:,:2],target[:,:2],R.T@V,H.T@D

def fit():
    R,A,B,Y,Z=compare()
    s=sums(np.load(Path(__file__).with_name('many.npz'))['z'])
    m,e,o=s
    e*=1e-18;o*=1e-18
    w=np.load(Path(__file__).with_name('trial.npz'))['z']
    c=(w[:,0]@w[:,1:].reshape(-1,2,15).sum(1))/w[:,0].sum()
    print('first response svd',np.linalg.svd(Y,compute_uv=False),np.linalg.svd(Z,compute_uv=False))
    proxy=A.sum(1)
    adj=B.sum(1)
    for ratio in (0,1,10,100,1000):
        G=Y@Y.T+ratio*(Z@Z.T)
        G=.05**2*G+(.03**2*e+.05**2*o)+np.eye(15)*1e-25
        print('min',np.linalg.eigvalsh(G)[0])
        for aim in [proxy,c,adj]:
            y=np.linalg.solve(G,aim)
            y/=np.linalg.norm(y)
            print('values',*(f'{z:.3g}' for z in [proxy@y,adj@y,c@y,.05*np.linalg.norm(y@Y),.05*np.linalg.norm(y@Z),.03*np.sqrt(abs(y@e@y)),.05*np.sqrt(abs(y@o@y))]))
if __name__=='__main__':fit()
