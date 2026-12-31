"""Finite Galerkin matrix exponential for an illustrative interacting M2.
This is deterministic generator algebra, not simulation or physical time integration.
"""
import numpy as np, itertools, json
from scipy.linalg import cholesky,solve_triangular,expm
r,u,k,T,g,Gamma=1.,1.,.5,1.,.2,1.
def moments(dx=.1,maxdegree=14):
    x=np.arange(-5,5+dx/2,dx); X,Y=np.meshgrid(x,x,indexing='ij')
    Q=X*X+Y*Y; f=np.exp(-((r+k)*Q/2+u*Q**2/4)/T)
    E=np.exp(k*x[:,None]*x[None,:]/T)
    norm=(f*(E@f@E.T)).sum()
    exp2=[(a,b) for a in range(maxdegree+1) for b in range(maxdegree+1-a)]
    left=np.stack([(f*X**a*Y**b).ravel() for a,b in exp2])
    right=np.stack([(E@(f*X**a*Y**b)@E.T).ravel() for a,b in exp2])
    vals=left@right.T/norm
    return {(a,b,c,d):vals[i,j] for i,(a,b) in enumerate(exp2) for j,(c,d) in enumerate(exp2) if a+b+c+d<=maxdegree}
def make(m,D):
    basis=[q for q in itertools.product(range(D+1),repeat=4) if sum(q)<=D and sum(q)%2]
    size=len(basis); K=np.zeros((4,4))
    K[0,1]=-1;K[1,0]=1;K[2,3]=-1;K[3,2]=1
    add=lambda a,b:tuple(x+y for x,y in zip(a,b))
    def shifted(a,i,amount):
        z=list(a); z[i]+=amount;return tuple(z)
    def deriv_pair(a,b,i,j):
        if not a[i] or not b[j]: return 0.
        power=shifted(shifted(add(a,b),i,-1),j,-1)
        return a[i]*b[j]*m[power]
    gram=np.array([[m[add(a,b)] for b in basis] for a in basis])
    op=np.zeros_like(gram)
    # exact Gibbs bilinear formula
    for ia,a in enumerate(basis):
        for ib,b in enumerate(basis):
            op[ia,ib]=-T*sum((Gamma*(i==j)+g*K[i,j])*deriv_pair(a,b,i,j) for i in range(4) for j in range(4) if i==j or K[i,j])
    # independent direct generator monomial expansion, b drift coupled through H
    op2=np.zeros_like(gram)
    Hlin=(r+k)*np.eye(4); Hlin[0,2]=Hlin[2,0]=Hlin[1,3]=Hlin[3,1]=-k
    Bmat=-Gamma*np.eye(4)+g*K
    lin=Bmat@Hlin
    for ib,b in enumerate(basis):
        p={}
        def addterm(q,v): p[q]=p.get(q,0)+v
        for i in range(4):
            if b[i]>=2: addterm(shifted(b,i,-2),Gamma*T*b[i]*(b[i]-1))
            if not b[i]:continue
            d=shifted(b,i,-1)
            for j in range(4):
                if lin[i,j]: addterm(shifted(d,j,1),b[i]*lin[i,j])
                if Bmat[i,j]:
                    for ell in range((j//2)*2,(j//2)*2+2):
                        addterm(shifted(shifted(d,j,1),ell,2),b[i]*Bmat[i,j]*u)
        for ia,a in enumerate(basis):op2[ia,ib]=sum(v*m[add(a,q)] for q,v in p.items())
    L=cholesky(gram,lower=True)
    # coordinate transform f coefficient c -> L^T c
    tmp=solve_triangular(L,op,lower=True)
    A=solve_triangular(L,tmp.T,lower=True).T
    U=np.zeros(size);V=np.zeros(size)
    U[basis.index((1,0,0,0))]=1.;V[basis.index((0,1,0,0))]=1.
    U=L.T@U;V=L.T@V
    HUU=r+k+4*u*m[(2,0,0,0)]
    M=(Gamma**2+g**2)*T*HUU
    out=[]
    for h in [.001,.005,.01,.02,.03]:
        P=expm(h*A)
        F=U@P@V - V@P@U
        lo=2*g*T*h-M*h*h;hi=2*g*T*h+M*h*h
        assert lo < F < hi
        out.append(dict(h=h,F=float(F),lower=float(lo),upper=float(hi),F_over_h=float(F/h)))
    rel=np.linalg.norm(op-op2)/np.linalg.norm(op)
    assert rel<1.e-10
    return dict(degree=D,dimension=size,relative_generator_matrix_error=float(rel),HUU=float(HUU),M=float(M),finite_h_guaranteed=g*T/M,rows=out)
if __name__=='__main__':
    # degree 7 direct generator cross uses max total degree 16
    a=moments(.1,16); b=moments(.05,16)
    results=[dict(step=dx,runs=[make(z,N) for N in [1,3,5,7]]) for dx,z in [(0.1,a),(0.05,b)]]
    print(json.dumps(dict(scope='illustrative two-site O(2) quartic model; deterministic finite Galerkin generator matrix exponentials; not physical acquisition or Phase04 numerical confirmation',results=results),indent=2))
