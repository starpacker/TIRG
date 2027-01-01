"""Numerical check of EMBEDDING_ZH.md on two doubly stochastic kernels.
One time unit per observation. Requires NumPy and SciPy. No fitting or simulation.
"""
import numpy as np
import scipy.linalg as la
from scipy.special import rel_entr


def check(K, k):
    n = K.shape[0]
    eye = np.eye(n)
    rev = K.T
    step = (1-1/k)*K + eye/k
    W = la.inv(2*eye-(K+rev)/2)
    forward = np.kron(np.roll(np.eye(k), 1, axis=1), eye)
    forward[-n:,:n] = step
    reset = np.kron(np.ones((k,k))/k, W)
    I = np.eye(n*k)
    G = k*(forward-I)+(forward.T-I)/k+(reset-I)/k
    P = la.expm(G)
    if min(P.min(),W.min())<=0 or max(abs(P.sum(axis=0)-1))>1e-10 or max(abs(P.sum(axis=1)-1))>1e-10:
        raise ArithmeticError("bad transition kernel")
    sampled = rel_entr(P,P.T).sum()/(n*k)
    # Actual path rate, after dropping any clock-event labels.
    offdiag = G.copy()
    np.fill_diagonal(offdiag,0)
    path = rel_entr(offdiag,offdiag.T).sum()/(n*k)
    # Hidden state order (phase, original state). Sum over both outer phases.
    right = P.reshape(k,n,k,n).sum(axis=2)
    left = P.T.reshape(k,n,k,n).sum(axis=2)
    law = np.einsum("jba,jbc->abc",left,right)/(n*k)
    true = np.einsum("ab,bc->abc",K,K)/n
    tv = np.abs(law-true).sum()/2
    projected = law.sum(axis=2)
    coarse = rel_entr(projected,projected.T).sum()
    if not (-1e-10<=coarse<=sampled+1e-9<=path+1e-8 and 0<=tv<=1):
        raise ArithmeticError("information processing")
    return tv,coarse,sampled,path


def run(label,K):
    print(label,"D=%.7f"%(rel_entr(K,K.T).sum()/len(K)))
    print("k TV_3 projected_D sampled_D path_S")
    for k in [4,8,16,32,64,128,256,512]:
        print(k,*(f"{x:.7f}" for x in check(K,k)))


if __name__=="__main__":
    run("reversible_flip",np.array([[0.,1.],[1.,0.]]))
    run("biased_cycle",np.array([[.15,.75,.10],[.10,.15,.75],[.75,.10,.15]]))
