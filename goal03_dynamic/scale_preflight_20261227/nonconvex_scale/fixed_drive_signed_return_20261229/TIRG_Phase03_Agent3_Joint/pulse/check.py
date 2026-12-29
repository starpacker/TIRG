"""Small deterministic algebra tests for the pulse and arbitrary noisy-cut arguments."""
import numpy as np

def near(a,b):
    np.testing.assert_allclose(a,b,atol=5e-10,rtol=5e-10)

r=np.random.default_rng(302912)
for j in range(256):
    n=j%7+2
    g=lambda *d:r.normal(size=d)
    I=np.eye(n)
    B0=g(n,n)
    P=np.linalg.inv(I+B0.T@B0)
    S=np.linalg.inv(P)
    e=g(n)
    A=g(n,n)
    D=g(n+2,n)
    K=P@D.T
    Pd=A@P+P@A.T+2*I-K@K.T/2
    F=A-K@D/2
    near(-S@Pd@S+S@F+F.T@S,-2*S@S-D.T@D/2)
    B=S.copy()
    for s in [.01,.06,.14]:
        V=np.linalg.inv(I-s*P)
        v=V@e
        near(e@(s*V@Pd@V+V@F+F.T@V)@e,
             2*v@A@v+2*s*(v@v)-s*(v@K)@(v@K)/2-v@K@D@e)
        B+=.001*V
    a=10**r.uniform(-4,0)
    t=g(n)
    if e@t<0:t=-t
    u=(e@t)/2
    w=t*u/(t@t)
    J=S+2*a*B
    d=np.linalg.solve(J,w)
    ne=e-d
    actual=(ne@S@ne-e@S@e)/2+a*(ne@B@ne-e@B@e)
    near(actual,-e@w+d@w/2)
    assert actual<=-u*u/(t@t)+1e-12
    # Conditional noisy cut need not reveal the arm or continuous low block.
    p=r.uniform(size=(5,6,7))
    p/=p.sum()
    Y=g(*p.shape)
    U=np.tanh(g(*p.shape))
    W=np.tanh(g(*p.shape))
    def cut(Z):return (p*Z).sum(axis=(0,1),keepdims=True)/p.sum(axis=(0,1),keepdims=True)
    def cov(Z):return cut(Z*W)-cut(Z)*cut(W)
    def low(Z):return (p*Z).sum(axis=(1,2),keepdims=True)/p.sum(axis=(1,2),keepdims=True)
    diff=Y-low(Y)
    near(cov(Y)-cov(low(Y)),cov(diff))
    bound=np.max(abs(diff))*np.sqrt((p*U**2).sum()*(p*W**2).sum())
    assert abs((p*U*cov(diff)).sum())<=bound+1e-12
print("PASS 256 pulse, Riccati and non-nested noisy-cut identities")
