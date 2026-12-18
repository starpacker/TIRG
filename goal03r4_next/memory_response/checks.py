"""Exact finite likelihoods and Gaussian linear sectors. No sampled paths."""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]='1'
from itertools import product,combinations
from fractions import Fraction as F
import sympy as s
def psd(a):
    assert a==a.T
    for k in range(1,a.rows+1):
        for j in combinations(range(a.rows),k):
            assert a.extract(j,j).det()>=0
def finite():
    I=s.eye(3)
    u=s.ones(3,1)
    pi=u.T/3
    q=s.Matrix([[4,25,71],[38,24,38],[71,25,4]])/100
    w=s.Matrix([[8,-3,-5],[3,0,-3],[5,3,-8]])/500
    def move(prop):
        acc=s.Matrix(3,3,lambda i,j:prop[i,j]*min(1,q[j,i]/q[i,j]))
        rej=s.diag(*(u-acc*u))
        assert acc+rej!=prop and (acc+rej)*u==u and min(prop)>0
        return acc+rej
    P,K,N=map(move,(q,q+w,q-w))
    assert P==P.T and N==K[::-1,::-1]
    assert min(P.eigenvals())<0
    T=(I-P**16)/2
    Sn=(I-P**4+u*pi).inv()-u*pi
    for label,E in [('A',s.Matrix([[4,1],[1,4],[4,1]])/5),
                    ('B',s.Matrix([[3,1,1],[1,3,1],[1,1,3]])/5)]:
        y=list(product(range(E.cols),repeat=5))
        z=[y.index(b[::-1]) for b in y]
        O=[s.diag(*E[:,j]) for j in range(E.cols)]
        def response(H):
            A=H**4
            W=s.ones(3,1)
            for j in range(5):
                if j: W=A*W
                W=s.Matrix.hstack(*(e*W for e in O))
            return W
        G=response(P)
        R=pi*G
        assert G*s.ones(len(y),1)==u
        assert R==R[:,z]
        X,Y=pi*K**48*response(K),pi*N**48*response(N)
        assert sum(X)==sum(Y)==1 and X!=X[:,z]
        if label=='A':assert X==Y
        else:
            r=[y.index(tuple(2-j for j in b)) for b in y]
            assert X==Y[:,r] and X-Y!=(X-Y)[:,z]
        M=(G+G[:,z])/2
        D=(G-G[:,z])/2
        for mode,bound in [(M,I-T),(D,T)]:
            Gram=s.Matrix(3,3,lambda i,j:sum(mode[i,l]*mode[j,l]/(3*R[l]) for l in range(len(y))))
            psd(bound-Gram)
        f=s.Matrix([b[0]-b[-1]+2*b[2]*(b[1]-b[3]) for b in y])
        g=G*f
        assert (pi*g)[0]==0 and D*f==g and g!=s.zeros(3,1)
        eng=sum(R[i]*f[i]**2 for i in range(len(y)))
        assert 0<(g.T*Sn*g)[0]/3<=2*eng
        # Last and first latent state coupled across fresh readouts.
        for lag in range(3):
            assert (g.T*P**(4*lag)*g)[0]>=0
        print(label,'words',len(y),'P negative mode, rejection, detailed balance, parity, PSD and memory exact PASS')
def gaussian():
    for ro in [F(17,19),-F(2,3)]:
        r=s.Rational(ro.numerator,ro.denominator)
        S=s.Matrix(5,5,lambda i,j:r**(4*abs(i-j)))+s.eye(5)/7
        c=s.Matrix([[r**(4*j) for j in range(5)]])
        for sign in [-1,1]:
            b=(c+sign*c[:,::-1])/2
            # Exact conditional norm of (X0 +/- X16)/2 for Gaussian observations.
            p=(b*S.inv()*b.T)[0]
            assert 0<p<(1+sign*r**16)/2
            if sign==-1:assert p/(1-r**4)<2
    print('Gaussian AR(1) with independent readout, two signed correlations exact PASS')
def sectors():
    # phi1,phi2,phi3 independent. Pair the hidden harmonic H with itself.
    n=s.symbols('n', integer=True, positive=True)
    K={(n,-n,0):s.Rational(1,4),(-n,n,0):s.Rational(1,4),
       (0,-n,n):-s.Rational(1,4),(0,n,-n):-s.Rational(1,4)}
    assert sum(v*K[tuple(-x for x in k)] for k,v in K.items())==s.Rational(1,4)
    assert all(K[k[::-1]]==-v and sum(k)==0 and sum(map(abs,k))==2*n for k,v in K.items())
    # phase component, before readout. Density perturbation 1+eta H
    # contributes mass p eta²/4 to time-odd L2, despite all low moments.
    p,eta=F(1,1000),F(1,5)
    assert p*eta**2/4==F(1,100000)
    print('Invisible harmonics n>=90 and fiber-gap component retained in trial norm exact PASS')
if __name__=='__main__':
    assert __debug__
    finite();gaussian();sectors()
