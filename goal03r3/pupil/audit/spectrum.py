"""A separately rounded inverse and continuous-spectrum proof for the pupil pairing."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from fractions import Fraction as F
from math import factorial,ceil
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[2]
S=2**78
Z=2**68
n=63
def eye(n):
    return np.eye(n,dtype=object)
def integer(M):
    return np.array([[int(float(z)*S) for z in row] for row in M],dtype=object)
def invert(M):
    A=np.asarray(M,float)/float(S)
    Y=integer(np.linalg.inv(A))
    return np.tril(Y)+np.tril(Y,-1).T
def radius(M):
    return max(sum(abs(x) for x in row) for row in M)
def positive(M):
    # Candidate transform via floating Cholesky. Only a strictly dominant
    # exact integer congruence can certify a positive lower matrix.
    if not np.array_equal(M,M.T):raise ValueError
    try:
        T=integer(np.linalg.inv(np.linalg.cholesky(np.asarray(M,float)/float(S))))
    except np.linalg.LinAlgError:return False
    G=T@M@T.T
    return all(2*x>sum(abs(y) for y in row) for x,row in zip(G.diagonal(),G))

def model():
    with np.load(base/'weakdual/spectrum/candidate3.npz') as d:
        W=[np.array([[int(float(x)*Z)*(S//Z) for x in row] for row in z],dtype=object) for z in d['W']]
    I=eye(62)
    for z in W:
        assert positive(z-S//10000*I) and np.array_equal(z,z.T)
    with np.load(base/'adjoint/beta.npz') as d:
        v=d['b'];beta=d['beta']
    assert np.all(v[:,63]==0) and np.all(beta[:,63]==0)
    return W,v,beta

def norm_coeff():
    # Cosh and sinh through degree 20, both charged the entire 21st-order remainder.
    c=F(9,320)
    terms=[c**j/factorial(j) for j in range(23)]
    tail=terms[21]/(1-c/22)
    return [ceil(S*(sum(terms[j:21:2])+tail)) for j in (2,1)]

def matrices(q,W,v,beta):
    m=(319000,709000)[q]
    k=(F('.812'),F('.569'))[q]
    b=[F(float(t)) for t in v[q,:63][::-1]]
    p=[F(float(t)) for t in beta[q,:63][::-1]]
    assert min(p)>0
    slack=1-sum(x*x/y for x,y in zip(b,p))
    assert slack>0
    a=[x/y for x,y in zip(b,p)]
    # M >= B^{-1}/m + C W_q + S W_(1-q) in Loewner order.
    M=np.array([[ceil(S*((1/p[i] if i==j else 0)+a[i]*a[j]/slack)/m)
                        for j in range(n)] for i in range(n)],object)
    c,s=norm_coeff()
    M[:62,:62]+=(c*W[q]+s*W[1-q])//S
    M+=2*n*eye(n)
    assert positive(M)
    H=invert(M)
    # 2H-H M H <= M^{-1}. Every matrix uses scale S.
    J=2*H-(H@M@H)//(S*S)-n*eye(n)
    D=invert(W[q])
    R=S*S*eye(62)-W[q]@D
    rem=max(radius(R),radius(R.T))
    # W has eigenvalues >= floor(S/10000)/S > 1/10001.
    penalty=ceil(F(10001*rem*rem,S**3))
    U=2*D-(D@W[q]@D)//(S*S)+penalty*eye(62)+62*eye(62)
    assert positive(J) and positive(U)
    L=np.eye(n,k=-1,dtype=object)
    H0=np.zeros((n,n),object)
    H0[1:,1:]=U
    A=J-ceil(S/k)*eye(n)-H0
    B=-L@J-J@L.T
    C=L@J@L.T+H0
    assert positive(S*eye(n)+C)
    print('parity, slack, W inverse remainder',q,float(slack),float(F(penalty,S)),flush=True)
    return A,B,C

def certify(A,B,C):
    # Linear interpolation defect: (x-l)(r-x) C. C is PSD.
    # Cover by symmetric margins at both ends on each accepted subinterval.
    stack=[(-1,1,1)]
    cells=[]
    while stack:
        l,r,d=stack.pop()
        assert d<=2**16
        def safe(t):
            return positive(4*d*d*A+4*d*t*B+(4*t*t-(r-l)**2)*C)
        if safe(l) and safe(r):
            cells.append((F(l,d),F(r,d)))
        else:
            stack.extend(((2*l,l+r,2*d),(l+r,2*r,2*d)))
    cells.sort()
    assert cells[0][0]==-1 and cells[-1][1]==1
    assert all(a[1]==b[0] for a,b in zip(cells,cells[1:]))
    print('interval count, min width, max width',len(cells),min(b-a for a,b in cells),max(b-a for a,b in cells),flush=True)

if __name__=='__main__':
    data=model()
    for q in range(2):certify(*matrices(q,*data))
