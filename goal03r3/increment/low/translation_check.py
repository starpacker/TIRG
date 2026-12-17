"""A real-basis matrix audit and an exact multilinear identity check."""
from translation import *
import numpy as np

def check_traces():
    orbit=sorted(x for x in K if sum(a*b for a,b in zip(x,(1,7,49)))>0)
    assert len(orbit)==61
    basis={(0,0,0):np.eye(123)[-1]}
    for j,x in enumerate(orbit):
        b=np.zeros(123,dtype=np.complex128)
        b[2*j:2*j+2]=np.array([1,1j])/np.sqrt(2*K[x])
        basis[x]=b
        basis[tuple(-v for v in x)]=b.conj()
    for i,k in enumerate(seen):
        M=np.zeros((123,123))
        for x,b in basis.items():
            y=tuple(u-v for u,v in zip(k,x))
            if y in basis:M-=.18*dot(x,y)*np.outer(b,basis[y]).real
        assert abs(M-M.T).max()<1e-15
        eig=np.linalg.eigvalsh(M)
        err=max(abs(sum(eig**p)/float(traces(i)[p])-1) for p in range(2,17,2))
        assert err<1e-12
        print('i, max relative discrepancy over even traces',i,err)

def displacement():
    A=(3,5,11)
    B=(2,7,13)
    m=1000
    # Multilinearity in nine variables makes {0,1}^9 exhaustive.
    tests=0
    for point in product((0,1),repeat=9):
        x,d,f=point[:3],point[3:6],point[6:]
        z=[x[i]+d[i] for i in J]
        v=[(m-q[i])*z[i]+f[i] for i in J]
        D=[B[i]*(m*(q[i-1]+q[(i+1)%3])-q[i-1]*q[(i+1)%3]) for i in J]
        def L(w):return sum(-m*A[i]*x[i-1]*x[(i+1)%3]*w[i]+B[i]*x[i]*w[i-1]*w[(i+1)%3] for i in J)
        exact=L(v)-L([m*t for t in z])
        expand=sum(m*A[i]*q[i]-D[i] for i in J)*prod(x)
        for i in J:
            j,k=(i+1)%3,(i+2)%3
            expand+=(m*A[i]*q[i]-D[j]-D[k])*x[j]*x[k]*d[i]-D[i]*x[i]*d[j]*d[k]
            expand+=f[i]*((B[j]*(m-q[k])+B[k]*(m-q[j])-m*A[i])*x[j]*x[k]
                        +B[j]*(m-q[k])*x[j]*d[k]+B[k]*(m-q[j])*x[k]*d[j])
            expand+=B[i]*x[i]*f[j]*f[k]
        assert exact==expand
        tests+=1
    print('exact displacement tests',tests)
if __name__=='__main__':
    check_traces()
    displacement()
