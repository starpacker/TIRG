"""Exact six-state branch, sign and projected-rank controls.
No floating arithmetic in any assertion on integer measures/powering.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
from mpmath import iv
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'goal03r3/fold'))
from exact import chain, read
iv.dps=46
def rat(n,d):return iv.mpf(int(n))/int(d)
powm=np.linalg.matrix_power
one=np.ones(6,dtype=object)
def wing(arm,drive,damp):
    E=read(arm)
    Q=3*E-2          # [22,1,1]/24
    R=12*np.eye(3,dtype=object)+1
    assert np.array_equal(Q@R,36*E)
    W=np.kron(R,R)
    K,A=chain(drive)
    h=np.array([408-(3-i%3)*damp for i in range(6)],dtype=object)
    row=408**2
    rejected=np.diag(K-A)*h
    assert np.all(rejected>0)
    K=K*h[:,None]
    assert np.array_equal(K,A*h[:,None]+np.diag(rejected))
    wrong=A*h[:,None]+np.diag(row-A.sum(1)*h)
    assert np.all(wrong.sum(1)==row)
    prep=powm(K.T,48)@one
    P=powm(K,4)
    # Direct and defect evolution in the same scale. Rz obtained by K, not K^T.
    # Compute Lz-Rz by telescoping. R's prehistory equals one with prep denominator.
    start=one*row**48
    source=sum((powm(K.T,i)@((K.T-K)@one+K@one-row*one))*row**(47-i) for i in range(48))
    assert np.array_equal(source,prep-start)
    DP=sum(powm(K.T,i)@(K.T-K)@powm(K,3-i) for i in range(4))
    assert np.array_equal(DP,P.T-P)
    lead=[];gap=[]
    for near in Q.T:
        for far in Q.T:
            a=far*start
            b=near*(P@a)
            err=near*(P.T@(far*source)+DP@a)
            lead.append(P@b)
            gap.append(P.T@err+DP@b)
    C=2*np.asarray(lead)+np.asarray(gap)
    D=np.asarray(gap)
    norm=4*row**48*6*row**64*10*24**4
    full=norm*15**4
    heads=[];mass=0
    exact=iv.mpf(0)
    chi=iv.mpf(0);bound=iv.mpf(0)
    cheap=iv.mpf(0)
    eta=F(0)
    for mid in E.T:
        M=(C*mid)@C.T-(D*mid)@D.T
        T=(D*mid)@C.T-(C*mid)@D.T
        assert np.array_equal(M,M.T) and np.array_equal(T,-T.T)
        if not drive:assert not T.any()
        # Exact projection on antisymmetric matrices x_i - x_j, rank <= 2.
        d=T.sum(1)
        scale=9
        U=d[:,None]-d[None,:]
        while not (scale*M>abs(U)).all():scale*=2
        for a,b,z in zip(M.flat,T.flat,U.flat):
            # Actual film under readout smoothing cannot increase this norm.
            bound+=rat((scale*b-z)**2,norm*a*scale**2)
            eta=max(eta,F(abs(scale*b-z),scale*(a-abs(b))))
        m=W.T@M@W
        t=W.T@T@W
        u=W.T@U@W
        heads.append(m+t)
        for i in range(9):
            for j in range(9):
                z=prep*E[:,i%3]
                for e in [E[:,i//3],mid,E[:,j//3],E[:,j%3]]:z=(z@P)*e
                num=sum(z)
                mass+=num
                a,b,r=m[i,j],t[i,j],u[i,j]
                assert (a+b)*6*row**64*10**5==full*num
                chi+=rat((scale*b-r)**2,full*a*scale**2)
                exact+=rat(b,full)*iv.log(rat(a+b,a-b))
                cheap+=rat(r,full*scale)*iv.log(rat(scale*a+r,scale*a-r))
                assert F(1,10**4)<F(a+b,a-b)<10**4
                assert F(1,10**4)<F(scale*a+r,scale*a-r)<10**4
    assert mass==sum(one@powm(K,64))*10**5
    assert (mass<6*row**64*10**5)==bool(damp)
    if drive:
        assert 0<chi<bound and eta<1
        t=cheap/(1+rat(eta.numerator,eta.denominator))
        e=rat(2*eta.numerator,eta.numerator+eta.denominator)
        assert exact-t<e*(exact+iv.sqrt(2*exact))
        assert t-exact<e*iv.sqrt(2*t)/(1-e)
        print(arm,drive,damp,'mass',float(F(mass,6*row**64*10**5)),'KL, rank2, error2, node cap, rel',
              *[float(x.b) for x in [exact,cheap,chi,bound]],float(eta))
    else:
        assert exact==0 and cheap==0
        print(arm,'passive, all node wedges exactly zero')
    return np.array(heads,dtype=object)
def main():
    assert __debug__
    for arm in 'AB':
        wing(arm,0,0)
        for d in (0,1):
            plus=wing(arm,1,d)
            minus=wing(arm,-1,d)
            assert np.array_equal(plus,minus)==(arm=='A')
            if arm=='B':
                flip=lambda i:(-i)%3
                w=[3*flip(j//3)+flip(j%3) for j in range(9)]
                assert np.array_equal(plus,minus[[0,2,1]][:,w][:,:,w])
                assert not np.array_equal(plus-plus.transpose(0,2,1),minus-minus.transpose(0,2,1))
    print('243 words per case, original passive gate and explicit rejected branch, sign and deficit checks passed')
if __name__=='__main__':main()
