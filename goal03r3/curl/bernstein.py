"""Bernstein hull over all constant holding probabilities in [0.92,1].
Candidate design, not a physical confidence interval.
"""
from quota import *
from exact import weights
from math import comb
from scipy.linalg import null_space
def blocks():
    prob,t=clock(.5)
    N=np.array(list(product(range(5),repeat=4))).sum(1)
    base=[]
    sig=[]
    SD=np.sqrt(2*v[1]*v[5]*v[2]**2/24)
    for j in range(17):
        x=prob[N==j]
        z=t[:,N==j]
        x=x/x.sum()
        cols={}
        Z=design(x,z,cols)
        coeff=wick(cols)
        base.append(np.column_stack([.163*SD*Z['harmonic'],.305*coeff[3],.305*coeff[5]]))
        sig.append(response(x,z))
    return np.array(base),np.array(sig)
def restrict(left=.92):
    H=np.zeros((17,17))
    for i in range(17):
        for n in range(i,17):
            H[i,n]=comb(16-i,n-i)*left**(n-i)*(1-left)**(16-n)
    return H
def show(w,t,u,L):
    sd=np.linalg.norm(w@L)
    vals=u@w
    bounds=np.sqrt(2)*np.linalg.norm(w@t,axis=1)
    print('SD, direct low/high, startup bound, fraction, L1',
          ' '.join('%.8g'%x for x in (sd,min(vals),max(vals),max(bounds),max(bounds)/min(vals),sum(abs(w)))))
def run():
    x,y=blocks()
    H=restrict()
    t=np.einsum('ij,jkl->ikl',H,x,optimize=True)
    u=H@y
    ref=.94
    p=np.array([comb(16,n)*ref**n*(1-ref)**(16-n) for n in range(17)])
    cov=covariance(ref,np.full(10,.001))
    L=np.linalg.cholesky(cov)
    old=np.array(list(map(float,weights())))
    show(old,t,u,L)
    assert abs(old@(p@y)-9.895937e-7)<1e-12
    z=solve_triangular(L,operator(ref),lower=True)
    Q=null_space(z.T,rcond=1e-10)
    assert Q.shape==(186,164)
    P=solve_triangular(L.T,Q)
    M=P.T@np.hstack(t)
    V,s,_=np.linalg.svd(M,full_matrices=False)
    c=V.T@(P.T@(p@y))
    for level in (6,7,8,9,10,11,12):
        r=c/(1+(10**level*s)**2)
        w=P@(V@(r/np.linalg.norm(r)))
        print('penalty 1e',level)
        show(w,t,u,L)
    print('stored after exact projection')
    w=np.array(list(map(float,weights('steady.txt'))))
    show(w,t,u,L)
if __name__=='__main__':run()
