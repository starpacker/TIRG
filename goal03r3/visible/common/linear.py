"""Candidate edge law with probabilities from the nominal masses."""
from search import f,C,np
def coeff(U,V,R,B,T):
    # move from U to partner V, plus partner to U
    mask=np.maximum(np.minimum(U,V),0.)
    p=B*np.power(np.maximum(V,1e-10)/np.maximum(U,1e-10),T)
    q=B*np.power(np.maximum(U,1e-10)/np.maximum(V,1e-10),T)
    return np.minimum(p,1),1-np.minimum(q,1)
def cost(U,V,R,X,Y,B,T,L,h,l,m,b=.007,z=.026):
    A,D=coeff(U,V,R,B,T)
    left=A*(X+U)
    right=D*(Y+V)
    a=left[0]+left[1]+right[0]+right[1]
    e=a/2
    F=f(*left,b,z)+f(*right,b,z)
    v=F/np.maximum(a,1e-300)
    return C(e,L)+v-h*((X[0]+X[1])/2)**2-l*((X[0]-X[1])/2)**2-m*(Y*Y/R).mean(axis=0)
def screen(orientation,B,T,L,h,l,m,b=.007,z=.026):
    # exact boundary stress, sparse chord stress, no physical proposals
    a=orientation
    U=np.array([1+a,1-a])[:,None]
    V=np.array([1-.5*a,1+.5*a])[:,None]
    R=np.array([1+.5*a,1-.5*a])[:,None]
    o=np.array([-1.,-.997,-.8,-.6,-.4,-.2,-.05,0,.05,.15,.35,.65,1.])
    X=np.array(np.meshgrid(o,o,o,o)).reshape(4,-1)*np.vstack((U,V))
    p=cost(U,V,R,X[:2],X[2:],B,T,L,h,l,m,b,z)
    return np.max(p),X[:,np.argmax(p)]
def deterministic():
    for B in [.45,.55,.65]:
        for T in [0,.25,.5]:
            for h,l,m in [(.85,.20,.75),(.95,.2,.62),(1.1,.3,.53),(1.18,.25,.43)]:
                print(B,T,h,l,m,'fee',round((h-l)*170+(l+m)*381,2),'nominal sup',*[round(screen(a,B,T,1.15,h,l,m)[0]*1e6) for a in [0,.1,.25,.4,.55]],flush=True)
if __name__=='__main__':deterministic()
