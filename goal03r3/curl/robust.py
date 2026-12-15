"""Sensitivity of the fixed exact operator filter to auxiliary acceptance rates."""
from quota import *
from exact import weights

def mixed(w,ps,prob=None):
    # One conditional perturbation, evaluated simultaneously for all p values.
    nc=np.array(list(product(range(5),repeat=4)))
    p=np.array(ps)[:,None]
    n=nc.sum(1)
    if prob is None:
        prob=np.array([1,4,6,4,1])[nc].prod(1)*p**n*(1-p)**(16-n)
    t=clock(.94)[1]
    omega=np.concatenate((w,-w))
    P=np.prod([A[k[i],t[i]] for i in range(4)],axis=0)
    launch=prob@(P@omega)
    cols=defaultdict(lambda:0)
    for i in range(4):
        left=np.delete(X,i,axis=0)
        factor=(P/A[k[i],t[i]])*omega
        z=R[k[i],t[i]]
        B=np.einsum('of,ofu->ou',factor,z,optimize=True)
        cols[min(i,2)]+=prob@B
        for j in range(4):
            if j==i:continue
            m=X[i]+X[j]
            b=wave(m)
            if b>9:continue
            rem=np.delete(X,[i,j],axis=0)
            key=tuple(sorted([wave(m),*(wave(x) for x in rem)]))
            y=D[k[j],t[j]]/A[k[j],t[j]][:,:,None]
            B=np.einsum('of,ofu,ofu->ou',factor,z,y,optimize=True)
            cols[key]+=18*int(X[j]@m)*((prob@B)@A[b])
    # The graph tabulation depends on clock counts only through t.
    from calibration import response
    direct=np.array([w@response(pi,t) for pi in prob])
    return launch,direct,cols

def triple_rates(shape):
    coeff=0.
    for i,c in enumerate(shape):
        b,d=sorted([shape[j] for j in range(3) if j!=i])
        coeff+=9*(b+d-c)*v[b]*v[d]*a[b]*a[d]
    return np.prod(a[list(shape)]),g*h*coeff

def launch_moments(p,steps=48):
    # A separate equal-time recursion to order g^2; no Gaussian draws.
    tri={}
    same=0.
    for i,j in combinations(range(4),2):
        for l,m in permutations(set(range(4))-{i,j}):
            z=X[i]+X[l]
            b=wave(z)
            if b>9:continue
            same+=324*(X[l]@z)*(-X[m]@z)*v[b]*a[k[l]]*v[k[l]]*a[k[m]]*v[k[m]]
    for i,j in permutations(range(4),2):
        z=X[i]+X[j]
        b=wave(z)
        if b>9:continue
        key=tuple(sorted([b,*(wave(x) for x in np.delete(X,[i,j],axis=0))]))
        tri[key]=tri.get(key,0)+18*(X[j]@z)*v[k[j]]*np.prod(np.delete(a[k],i))
    M={q:0. for q in tri}
    Y=0.
    for _ in range(steps):
        Y=(1-p+p*np.prod(a[k]))*Y+p*g*h*(sum(tri[q]*M[q] for q in tri)+g*h*same)
        for q in tri:
            d,b=triple_rates(q)
            M[q]=(1-p+p*d)*M[q]+p*b
    return M,Y

def main():
    ps=[.93,.935,.939,.94,.941,.945,.95,.97,1.]
    w=np.array(list(map(float,weights())))
    launch,sig,coef=mixed(w,ps)
    # The implementation in quota.wick normally expects 186 independent
    # rows. Evaluate each rate with a constant broadcast of its coefficients.
    def gram(j):
        def allrows(x):
            return np.repeat(np.asarray(x[j])[None,...],186,axis=0)
        out=wick({q:allrows(x) for q,x in coef.items()})
        return [np.linalg.norm(out[l][0]) for l in (3,5)]
    print('L1 of weights',sum(abs(w)))
    print('p, launch harmonic sd, order-one cubic/quintic sd, direct, preheat at order 1+1, 2+0, combined, stress ratio')
    for j,p in enumerate(ps):
        c,d=gram(j)
        M,Y=launch_moments(p)
        if p==.94:print('leading preheat triples',M,'quartet',Y)
        H=0
        for q in M:
            m=0
            for i,l in permutations(range(4),2):
                z=X[i]+X[l]
                b=wave(z)
                if b>9:continue
                key=tuple(sorted([b,*(wave(x) for x in np.delete(X,[i,l],axis=0))]))
                if q!=key:continue
                m+=18*(X[l]@z)*v[k[l]]*sum(coef[min(i,2)][j]*(a[k[l]]*a[b])**times)
            H+=g*h*(coef[q][j]+m)*M[q]
        E=launch[j]*Y
        b=abs(launch[j])*np.sqrt(2*v[1]*v[5]*v[2]**2/24)
        stress=(.163*b+.305*np.hypot(c,d))/abs(sig[j])
        print(' '.join('%.7g'%x for x in (p,b,c,d,sig[j],H,E,sig[j]+H+E,stress)))
if __name__=='__main__':main()
