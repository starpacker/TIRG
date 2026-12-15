"""Reversible two-state modulation of the calibration clock.
Same average rejection and pair rejection envelope. No sampling.
"""
from robust import *
def rates(r=.90,q=.10):
    delta=.00875-.06**2
    u=delta/(delta+(r-.06)**2)
    R=np.diag([.06-delta/(r-.06),r])
    pi=np.array([1-u,u])
    K=np.eye(2)+q*(pi[None,:]-np.eye(2))
    U=K-R
    assert U.min()>=0
    np.testing.assert_allclose(pi[:,None]*U,(pi[:,None]*U).T)
    assert abs(pi@np.diag(R)-.06)<1e-15
    assert abs(pi@np.diag(R)**2-.00875)<1e-15
    T=[np.eye(2)]
    for j in range(4):
        Z=np.zeros((2,2))
        T=[x@R+y@U for x,y in zip(T+[Z],[Z]+T)]
    nc=np.array(list(product(range(5),repeat=4)))
    T=np.array(T)
    V=T[nc[:,0]]@T[nc[:,1]]@T[nc[:,2]]@T[nc[:,3]]
    prob=V.sum(2).T
    np.testing.assert_allclose(prob.sum(1),1.)
    return pi,prob
def check():
    tests=[(.2,.1),(.5,.1),(.9,.1),(.9,.01),(.9,0)]
    p,prob=zip(*(rates(*case) for case in tests))
    w=np.array(list(map(float,weights('steady.txt'))))
    launch,sig,coef=mixed(w,[],np.vstack(prob))
    V=wick({q:np.pad(u,[(0,186-len(u))]+[(0,0)]*(u.ndim-1)) for q,u in coef.items()})
    print('r,q, direct, even RMS, odd RMS, even budget, odd budget, total/signal')
    for j,(r,q) in enumerate(tests):
        I=slice(2*j,2*j+2)
        even=np.sqrt(p[j]@launch[I]**2*2*v[1]*v[5]*v[2]**2/24)
        odd=np.sqrt(p[j]@(np.hstack([V[3],V[5]])[I]**2).sum(1))
        s=p[j]@sig[I]
        print(r,q,*('%.7g'%x for x in (s,even,odd,.163*even,.305*odd,(.163*even+.305*odd)/abs(s))))
if __name__=='__main__':check()
