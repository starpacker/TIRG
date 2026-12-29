"""Deterministic diagnostics on synthetic examples. No TIRG data or gate inputs."""
from itertools import product
import math
import numpy as np
from scipy.integrate import quad_vec


def top(v, p, h):
    total = 0.
    for k in np.argsort(-np.asarray(v)):
        m = min(h, p[k])
        total += m * v[k]
        h -= m
        if h <= 1e-14:
            break
    return total


def normal():
    # Scalar anti-symmetric component of a two-frame observation.
    for eps in [.1, .02, .005, .001, .0002]:
        L = eps**(-.5)
        atoms, p = np.array([0., L]), np.array([1-eps, eps])
        lp = np.log(p)
        def st(y):
            return -np.logaddexp(lp[0]-y*y/2, lp[1]-(y-L)**2/2)
        def f(n):
            out = np.zeros(3)
            for x, mass in zip(atoms,p):
                y = x+n
                ell = st(-y)-st(y)
                w = np.tanh(ell/2)
                out += mass*np.array([ell, w*w, ell*w*w])
            return out * math.exp(-n*n/2)/math.sqrt(2*math.pi)
        (I,H,iw), err = quad_vec(f, -13., 13., epsabs=1e-11, epsrel=1e-11, limit=150)
        assert err < 3e-11
        C, A = [], []
        for x in atoms:
            cost = (x+atoms)**2/2
            a = min(r-math.log(p[cost <= r].sum()) for r in cost)
            c = st(-x)
            assert -1e-12 <= a-c <= math.log1p(a)+1e-12
            C.append(c)
            A.append(a)
        th = top(A,p,H)
        gh = 2*math.log(1/H)+math.log(2.)
        bh = math.log(1/H)+.5*math.log(2*math.e/H)
        kh = math.log1p((math.log(2)+3)/H)
        assert -1e-12 <= I-iw <= 2*H+1e-12 and I >= 2*H-1e-12
        assert math.sqrt(I) <= math.sqrt(th)+math.sqrt(H*gh)+math.sqrt(2*H)
        assert math.sqrt(th) <= math.sqrt(I)+math.sqrt(H)*(math.sqrt(bh+1/math.e)+math.sqrt(gh)+math.sqrt(kh))
        t = top(4*atoms**2, p, H)
        assert I <= 2*H+t/2+math.sqrt(2*H*math.log(1/H)*t)
        print(f"rare mass {eps:.4g}  H {H:.8g}  KL {I:.8g}  top {th:.8g}  KL/top {I/th:.7g}")
    assert abs(I/th-1) < .005


def phases():
    rng = np.random.default_rng(721)
    for _ in range(15):
        x = rng.normal(size=(13,3))+1j*rng.normal(size=(13,3))
        z = x[4:9]
        for j in range(9):
            r = x[j+4-np.arange(5)]
            for q in [r, np.conj(r)]:
                a,b,c = (z.conj()*q).sum(axis=0)
                for beta in rng.uniform(-np.pi,np.pi,3):
                    be = np.exp(1j*beta)
                    for branch in ["A","B"]:
                        if branch == "A":
                            d = a+np.conj(c)*be**(-2)
                            theta = -np.angle(d)
                            ph = np.exp(1j*np.array([theta,beta,2*beta-theta]))
                        else:
                            d = a+c*be
                            theta = -np.angle(d)
                            ph = np.exp(1j*np.array([theta,beta,beta+theta]))
                        raw = np.sum(abs(z-ph*q)**2)
                        val = (abs(z)**2+abs(q)**2).sum()-2*((be*b).real+abs(d))
                        assert abs(raw-val) < 2e-12
        for y in [x, x-x.mean(axis=0), x-x[6]]:
            v = np.sort((abs(y)**2).sum(axis=1))[-2]
            raw = min((abs(z-x[j+4-np.arange(5)])**2).sum() for j in range(9))
            assert raw <= 16*v+1e-12
    print("phase reductions and joint reflection passed")


def markov():
    # A nonreversible hidden Markov chain with conditionally independent binary observations.
    P = np.array([[.15,.8,.05],[.02,.07,.91],[.63,.08,.29]])
    E = np.array([[.96,.04],[.6,.4],[.01,.99]])
    pi = np.linalg.solve(np.eye(3)-P.T+np.ones((3,3)), np.ones(3))
    one = np.ones(3)
    words = list(product(range(2), repeat=5))
    def forward(w):
        G = np.eye(3)
        for k in w:
            G = G @ (E[:,k,None]*P)
        return G
    Q = np.array([forward(w) for w in words])
    K = Q.sum(axis=0)
    assert np.max(abs(K-np.linalg.matrix_power(P,5))) < 1e-13
    p = pi @ Q @ one
    rev = np.array([words.index(w[::-1]) for w in words])
    q = p[rev]
    w = (p-q)/(p+q)
    H = p @ (w*w)
    assert H > 1e-8 and abs(p@w-H)<1e-13
    f = w-H
    D = np.einsum("i,ijk->jk",f,Q)
    u, v = D@one, pi@D/pi
    b = (u+v)/2
    S = (K+K.T*pi[None,:]/pi[:,None])/2
    # Exact block likelihoods through three blocks, from forward and reversed kernels.
    R = Q[rev].transpose((0,2,1))*pi[None,None,:]/pi[None,:,None]
    forward_state, backward_state = pi[None,:], pi[None,:]
    affinity = 1.
    for n in range(1,4):
        pf = forward_state@one
        pb = backward_state@one
        F = np.einsum("ai,bij->abj",forward_state,Q)
        B = np.einsum("ai,bij->abj",backward_state,R)
        new_p, new_q = F@one,B@one
        local_loss = 1-np.sqrt((new_p/pf[:,None])*(new_q/pb[:,None])).sum(axis=1)
        aj = (np.sqrt(pf*pb) @ local_loss)/affinity
        affinity *= 1-aj
        assert abs(affinity-np.sqrt(new_p*new_q).sum())<1e-13
        forward_state, backward_state = F.reshape((-1,3)),B.reshape((-1,3))
        obs = (np.indices([32]*n).reshape(n,-1))
        score = f[obs].sum(axis=0)
        direct = new_p.ravel()@(score**2)
        print(f"continuous diagnostic n={n}  affinity {affinity:.9g}  block loss {aj:.8g}")
    # Matrix propagation of exact centered additive-functional variance.
    G = np.eye(3)
    cumul = 0.
    variance = 0.
    for n in range(1,501):
        variance += H-H**2+2*cumul
        if n == 3:
            assert abs(variance-direct) < 5e-13
        cumul += pi @ D @ G @ D @ one
        G = G@K
        Bn2 = (pi*b) @ np.linalg.solve((1+1/n)*np.eye(3)-S,b)
        assert 0 <= variance <= n*(2*math.sqrt(H)+3*math.sqrt(Bn2))**2
    print(f"500 variance bounds passed  H {H:.8g}  B500^2 {Bn2:.8g}")


if __name__ == "__main__":
    normal()
    phases()
    markov()

