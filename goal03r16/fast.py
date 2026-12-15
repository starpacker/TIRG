"""Exact shell grouping for the 03R.15 auxiliary comparison. No SDE simulation."""
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'goal03r15'))
from mixed import mx, n, k, q, u, b, mean, gsample, code


def fast_noise(X=None):
    """Drop-in replacement for mixed.noise(X), for shell-constant weights."""
    if X is None:
        X = 1+.4*k
    _, first, idk = np.unique(k, return_index=True, return_inverse=True)
    assert np.array_equal(X, X[first][idk]) and X.min() > 0

    def coeff(t):
        m = t.shape[1]-1
        K, Y = k[t], q[t]
        f = .01*(K.sum(1)[:, None]-2*K)-float(b)/2 if m == 2 else np.full_like(Y, -1/6)
        J = Y.sum(1)**2 - (Y*Y).sum(1)
        return (-.5*m)*(Y*f).sum(1)/((X[t]*Y).sum(1)+J)

    # Each column (p,l) is grouped by momentum and unordered pair of shells.
    i,j = np.indices((n,n)).reshape(2,-1)
    P = code(u[i]+u[j])
    key = 100*P+10*np.minimum(idk[i],idk[j])+np.maximum(idk[i],idk[j])
    labels, rep, ids = np.unique(key, return_index=True, return_inverse=True)
    ip = np.arange(len(labels))
    lower = np.searchsorted(labels, labels//100*100)
    upper = np.searchsorted(labels, labels//100*100+100)
    row = np.repeat(ip, upper-lower)
    col = np.arange(len(row)) - np.repeat(np.cumsum(upper-lower)-(upper-lower)-lower,upper-lower)
    f,h = rep[row],rep[col]
    val = coeff(np.stack((n-1-i[f], n-1-j[f], i[h], j[h]), axis=1))
    H = csr_matrix((val.astype(complex), (row,col)), shape=(len(ip),len(ip)))
    HT = H.T.tocsr()
    # For a matrix element N[a,j] the first kernel index is -a.
    outids = ids.reshape(n,n)[:,::-1].ravel()
    def expand(g):
        return csr_matrix((np.ones(n*n, complex),g,np.arange(n*n+1)),shape=(n*n,len(ip)))
    E, U = expand(outids),expand(ids)
    UT,ET = U.T.tocsr(),E.T.tocsr()
    assert H.nnz == 40901 and len(ip)==4517

    t = mx.p3
    a, j, p = t.T
    v = coeff(t)
    A = csr_matrix((v.astype(complex),(n*(n-1-a)+j,p)), shape=(n*n,n))
    AT = A.T.tocsr()
    mask = p+j==n-1
    zero = np.eye(n)[61]
    div0 = zero*v[mask].sum()
    d0 = zero*(v[mask]/q[j[mask]]).sum()
    # Fourth-order divergence trace fixes p=-j and l=-a.
    i,j = np.indices((n,n)).reshape(2,-1)
    tr = 2*coeff(np.stack((n-1-i,j,n-1-j,i),axis=1)).reshape(n,n)
    sub = tr.sum(1)
    sd = tr@(1/q)

    wick = np.diag(1/q)[:,::-1].ravel()
    diag = -float(mx.e1)/(2*(X+q))
    N0 = np.diag(diag)
    c0 = zero*float(mx.e0)
    c1 = -2*X*diag

    def evaluate(x):
        z = x-mean
        lin = (A@z).reshape(n,n)
        quad = (E@(H@(UT@(np.outer(z,z).ravel()-wick)))).reshape(n,n)
        N = N0+lin+quad
        delta = N@(q*z)-div0-sub*z
        w = N.conj().ravel()
        g = (AT@w + 2*(U@(HT@(ET@w))).reshape(n,n)@z)[::-1]
        R = c0+c1*z-X*(lin@z-d0)-(2*X/3)*(quad@z-sd*z)+N@delta-g
        return N,R

    return evaluate


# The cubic orbit and the two polynomial matrices in 03R.15.
from mixed import cubic, L, D, Kdiff, grad, mult, dot, r
from scipy.linalg import cho_factor, cho_solve

_, der, contract, rate = cubic(L[3])
diag = np.diag_indices(n)
lamT = np.isin(k,L[3])/(24*np.sqrt(2)*3*np.sqrt(3))
sumK = k[None,:]+k[:,None]
Z1 = .0075*sumK-.02*Kdiff
Y1 = .01*Kdiff-.0075*sumK
P2 = code(u[:,None]+u[None,:]).ravel()
convolve = csr_matrix((np.ones(n*n,complex), (P2,np.arange(n*n))),shape=(13**3,n*n))
fr = float(r)-1


def fast_blocks(z,N,R,lam=.00165,alpha=1.):
    """Return (Y,Z,p,T), B where B is the B0 energy matrix in 03R.15."""
    H = der(z)
    f = (H@z)/ (2*rate)
    NN = N@N
    Zm = mult(z)
    z2 = convolve@np.outer(z,z).ravel()
    z2m = z2[D]
    R0 = fr*z-q*mean-(z2m@z)/6+.01*(2*(Zm@(k*z))-k*(Zm@z))
    lin = (H@(R0-R)+contract(NN+2*N))/rate + fr*f-(z2m@f)/2+(grad.T*Zm)@f
    p = R+lin/lam

    B = .5*z2m-(.02*Kdiff)*Zm
    B[diag] += 1+k
    Z = .125*z2m+Z1*Zm
    Z[diag] += 1+k-.00015*k**2
    v = f/lam
    prod = convolve@np.outer(v,.25*z-v/24).ravel()
    Y = Z+Y1*mult(v)+prod[D]-H/(2*lam)-(2*alpha)*NN
    Y[diag] -= alpha*dot(N,N)
    return (Y,Z,p,lamT/lam), B


def fast_J(bl,R,alpha=1.,ratio=.3,safety=.3):
    """Return the scalar J for positive D, or NaN on an unresolved node."""
    Y,Z,p,T = bl
    t = T/np.sqrt(alpha)
    def quad(A,x):
        return dot(x,cho_solve(cho_factor(A),x))
    try:
        Dm = Z.copy()
        Dm[diag] -= t/(4*ratio)
        pay = alpha*quad(Dm,R)/(4*safety)
        A = Y.copy()
        A[diag] -= ratio*t+pay
        return .25*quad(A,p)
    except np.linalg.LinAlgError:
        from envelope import bound
        return bound(bl,R,alpha,ratio,safety)[3]


if __name__=='__main__':
    from mixed import noise
    from time import perf_counter
    X = 1+.4*k
    rng = np.random.default_rng(4787611)
    quick, original = fast_noise(X),noise(X)
    nodes = [mean, np.zeros_like(mean), np.ones_like(mean), 10*np.ones_like(mean)]
    nodes += [gsample(rng) for _ in range(64)]
    def compare(x):
        a,b = quick(x)
        c,d = original(x)
        out = np.array([np.linalg.norm(a-c)/max(1,np.linalg.norm(c)),
                        np.linalg.norm(b-d)/max(1,np.linalg.norm(d))])
        assert (out<1.e-12).all()
        return out
    print('Relative L2 error N,R (unit denominator floor)',np.max([compare(x) for x in nodes],axis=0))
    for func,reps in ((original,1),(quick,10)):
        t = perf_counter()
        for _ in range(reps):
            for x in nodes:func(x)
        print(func.__qualname__, (perf_counter()-t)/reps/len(nodes),'seconds/node')

    from envelope import case,blocks,bound, spec, physical
    def trial(z):
        N,R=quick(z)
        bl,B=fast_blocks(z,N,R)
        return fast_J(bl,R)
    err = np.zeros(6)
    for z in nodes:
        N,R=quick(z)
        bl,B=fast_blocks(z,N,R)
        alt=blocks(z,N,R,case(z,N,R,L[3]),L[3],.00165,1.)
        B0 = np.diag(k+1)+.5*spec(physical(z)**2)[D]-.02*mult(k*z)
        j=fast_J(bl,R)
        ref=bound(alt,R,1.)[3]
        assert np.isnan(j) == np.isnan(ref)
        rel=lambda a,b: np.linalg.norm(a-b)/max(1,np.linalg.norm(b))
        err = np.maximum(err,[*[rel(a,b) for a,b in zip(bl,alt)],rel(B,B0),rel(j,ref) if np.isfinite(j) else 0.])
    print('Relative L2 errors Y,Z,p,T,B,J (unit denominator floor)',err)
    assert (err<1.e-11).all()
    t=perf_counter()
    for _ in range(5):
        for x in nodes:trial(x)
    print('N,R,blocks,J together', (perf_counter()-t)/5/len(nodes),'seconds/node')
