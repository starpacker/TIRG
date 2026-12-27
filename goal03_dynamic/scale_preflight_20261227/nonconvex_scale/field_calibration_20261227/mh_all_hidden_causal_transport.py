"""Causal triangular forward/reverse maps: zero determinant fee, all direct
hidden active force removed. Tests use deterministic true-kernel fixtures only.
"""
import numpy as np
from mh_all_hidden_nonlinear_transport import cameras,project,f,compact,W,wave,K,h,state,model,idx
from mh_local_affine_check import logk,data,logq
def ghat(x,mask):return mask*f(project(x))
def forward(X,mask):
    X,which=compact(X);c=np.zeros_like(X)
    for i in range(len(X)-1):c[i+1]=c[i]+h*ghat(X[i],mask)
    return (X-c)[which],c[which]
def inverse(Z,mask):
    Z,which=compact(Z);c=np.zeros_like(Z);X=Z.copy()
    for i in range(len(Z)-1):
        c[i+1]=c[i]+h*ghat(X[i],mask)
        X[i+1]=Z[i+1]+c[i+1]
    return X[which],c[which]
def reverse_inverse(Z,mask):
    X,c=inverse(Z[::-1],mask)
    return X[::-1],c[::-1]
def loggate(x,y):
    V,m=data(x,False);U,n=data(y,False)
    return V-U+logq(n,x)-logq(m,y)
def dot(a,b):return np.vdot(a,b).real
def check(label,amp):
    mask=cameras(label)
    P=np.array([state(amp*(1+.04*np.sin(i/4)),.3+.06*i)for i in range(17)])
    P[4]=P[3];P[11]=P[10]
    Z,c=forward(P,mask);X,c1=inverse(Z,mask);Q,cb=reverse_inverse(Z,mask)
    assert np.max(abs(X-P))<1e-12 and np.max(abs(c1-c))<1e-12
    Qt,_=forward(Q[::-1],mask);assert np.max(abs(Qt[::-1]-Z))<1e-12
    assert np.array_equal(P[:,~mask],Q[:,~mask]) and np.array_equal(P[:,~mask],Z[:,~mask])
    # Actual no-cap formulas when both reconstructed sources are in Jcap:
    maxerr=0.;total=0.;newp=0.;gate=0.
    for i in range(16):
        j=i+1
        if np.array_equal(P[i],P[j]):
            assert np.array_equal(Q[i],Q[j]) and np.array_equal(Z[i],Z[j]);continue
        _,Gp,fp=model(P[i]);_,Gq,fq=model(Q[j])
        d=Z[j]-Z[i]
        # exact with any clipping; hidden leftover is f-fhat.
        ap=fp-ghat(P[i],mask);aq=fq-ghat(Q[j],mask)
        # Note reverse shift c'_i-c'_j=h*fhat(Q_j); both residuals reduce to +/-d.
        rp=P[j]-P[i]+h*(Gp-fp);rq=Q[i]-Q[j]+h*(Gq-fq)
        assert np.max(abs(rp-(d+h*(Gp-ap))))<1e-12
        assert np.max(abs(rq-(-d+h*(Gq-aq))))<1e-12
        pred=-.5*dot(d,Gp+Gq-ap-aq)+h/4*(dot(Gq-aq,Gq-aq)-dot(Gp-ap,Gp-ap))
        gdiff=min(0.,loggate(P[i],P[j]))-min(0.,loggate(Q[j],Q[i]))
        assert abs(pred+gdiff-(logk(P[i],P[j])-logk(Q[j],Q[i])))<1e-11
        maxerr=max(maxerr,np.linalg.norm(mask*ap),np.linalg.norm(mask*aq))
        total+=pred+gdiff;gate+=gdiff
    print(label,amp,'actual fixture max fwd shift',np.max(np.linalg.norm(c,axis=1)),'back shift',np.max(np.linalg.norm(cb,axis=1)),
          'max relative hidden shift',np.max(np.linalg.norm(c-cb,axis=1)),
          'max J both',max(np.sum(K*abs(x)**2)for x in np.r_[P,Q]),
          'direct hidden force residue',maxerr,'accepted paired logratio',total,
          'true gate ratio sum',gate,'Jacobians exactly one')
if __name__=='__main__':
 for label in ('A','B'):
    for amp in (4.,16.,28.,60.):check(label,amp)
