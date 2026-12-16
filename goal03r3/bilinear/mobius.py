from blocks import *
from math import comb
def choose(i,j):
    return np.prod([comb(a,b) for a,b in zip(kinds[i],kinds[j])])
B=np.array([[int(choose(t,p)*choose(s,q)-choose(t,q)*choose(s,p)) for p,q in np.array(pairs)[keep]] for t,s in np.array(pairs)[keep]])
Bi=np.rint(np.linalg.inv(B)).astype(int)
assert np.array_equal(B@Bi,np.eye(15))
if __name__=='__main__':
    z=np.load(Path(__file__).with_name('pilot.npz'))['z']
    s=stats(z)
    m,e,o=s
    for i,x in enumerate(Bi):
        print(i,T[keep][i],S[keep][i],*('%.5g'%a for a in [x@m,np.sign(x@e@x)*np.sqrt(abs(x@e@x)),np.sign(x@o@x)*np.sqrt(abs(x@o@x))]))
    z0,z1=stats(z[:2048]),stats(z[2048:])
    for n in [1,2,3,4]:
        W=np.array([x for i,x in enumerate(Bi) if kinds[T[keep][i]].sum()+kinds[S[keep][i]].sum()>=n])
        print('n',n)
        for m,e,o in (z0,z1,s):
            A=.163**2*e+.305**2*o
            p=W@A@W.T
            eig=np.linalg.eigvalsh(p)
            print(eig[[0,-1]])
            u=W.T@np.linalg.solve(p+np.eye(len(p))*max(1e-6,1e-6-eig[0]),W@m)
            u/=np.linalg.norm(u)
            show(z0,u);show(z1,u)
