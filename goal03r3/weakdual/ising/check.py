"""Independent finite-cube, Gaussian and interacting-field consistency checks."""
from itertools import product
from kernel import np,compile_kernel,hidden,st,indices,frame,prepare,budget,fit
from scipy.special import xlogy,logsumexp
def matrix(b):
    _,i,j,_,_=indices()
    M=np.zeros((len(b),12,12))
    M[:,i,j]=M[:,j,i]=b
    return M

def tests():
    rng=np.random.default_rng(7282715001)
    cube=np.array(list(product((-1.,1.),repeat=12)))
    _,i,j,_,_=indices()
    pairs=cube[:,i]*cube[:,j]
    d=.015
    errors=[]
    for t in (.1,1,5,20):
        for _ in range(8):
            h=rng.normal(size=12)*t
            raw=.05*rng.normal(size=66)
            lp=cube@h+pairs@raw
            lp-=logsumexp(lp)
            p=np.exp(lp)
            r=np.clip(p@cube,-1,1)
            b=fit(raw[None],d)
            J=matrix(b)[0]
            L=np.linalg.eigvalsh(J)[-1]
            phi=pairs@b[0]
            fee=(1+d)*sum(b[0]**2)/2
            assert L<d/(1+d)+1e-12
            # Use exact 4096 sign tuples, then the closed Gaussian integral.
            independent=np.prod((1+cube*r)/2,axis=1)
            Z=np.log(independent@np.exp(phi))
            G=np.eye(12)-J
            Gaussian=-np.linalg.slogdet(G)[1]/2+r@np.linalg.solve(G,J@r)/2
            high=fee+d*(r@r)/2
            singles=np.sum((xlogy(1+r,1+r)+xlogy(1-r,1-r))/2)
            allkl=p@(lp+12*np.log(2))
            credit=(1-d)*singles+p@phi-fee
            errors.append((Gaussian-Z,high-Gaussian,allkl-credit))
    print('lowest margins for Gaussian comparison, trace price, full conditional entropy',np.min(errors,axis=0))
    assert np.min(errors)>-1e-10

    f,fn=compile_kernel()
    g,old=prepare()
    try:
        for t in (.5,1.,2.,3.):
            x=hidden.node(rng,80)*t
            # Direct products in physical space, separately from field.c.
            ids,i,j,_,_=indices()
            low=x.copy();low[:,st.hi]=0.
            square=st.space(low)**2
            high=np.zeros((len(x),12,123),complex)
            high[:,np.arange(12),ids]=x[:,ids]
            high[:,np.arange(12),122-ids]=x[:,ids].conj()
            waves=st.space(high.reshape(-1,123)).reshape(len(x),12,-1)
            M=-(waves*square[:,None,:])@waves.transpose(0,2,1)/(2*13**3)
            A,B,C=frame(x,fn)
            err=np.max(abs(B-M[:,i,j]))
            assert err<1e-11
            ph=fit(B,d)
            T=np.where(st.hi,x,-x)
            signs=rng.choice((-1,1),size=(len(x),12))
            T[:,ids]*=signs;T[:,122-ids]*=signs
            D,E,F=frame(T,fn)
            cov=np.max(abs(fit(E,d)-ph*signs[:,i]*signs[:,j]))
            assert cov<1e-10 and np.allclose(F,C,atol=1e-10)
            U,V,W=budget(x,old)
            prior=[np.max(abs(a-b)) for a,b in zip((A,B,C),(U,V,W))]
            assert max(prior)<2e-9
            print('scale, direct pairs, signed covariance, prior discrepancies',t,err,cov,*prior)
    finally:f();g()
if __name__=='__main__':tests()
