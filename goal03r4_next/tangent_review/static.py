"""Cold finite-coordinate differentiation, all 123 real coordinates.
Uses the first two rows of the existing static_score.check fixture.
"""
import os,sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tangent'))
import static_score as st
import prep as p
def fixture():
    rng=np.random.default_rng(44351729)
    x=p.fourier(rng.standard_normal((48,123)))/np.sqrt(p.K+1.6)
    e=p.fourier(rng.standard_normal((48,123)))
    return x,e
def diff(fn,x,t=1.e-4):
    n=p.fourier(np.eye(123))
    # Fourth-order symmetric rule. Field v and grad(u) have degree at most two.
    return (fn(x-2*t*n)-fn(x+2*t*n)+8*(fn(x+t*n)-fn(x-t*n)))/(12*t)
def cubic(x):
    q=(x[:,p.j1]*x[:,p.j2]*x[:,p.j3]).real@p.C[:,15]
    return q+x[:,61].real*p.L[15]
def field_check():
    x=fixture()[0][:2]
    _,_,G,_,_=p.st.action(x)
    gx=p.real(G)
    for arm in 'AB':
        H=p.hidden(arm)
        vis=~H[p.j1]&~H[p.j2]&~H[p.j3]
        assert int(sum(vis))==(0 if arm=='A' else 2)
        uv=(x[:,p.j1[vis]]*x[:,p.j2[vis]]*x[:,p.j3[vis]]).real@p.C[vis,15]
        if arm=='B':assert min(abs(uv))>1.e-7
        for expo in [0.,1.,2.]:
            fld=p.geom(arm,expo)
            v,grad,d=fld(x)
            dc=p.dot(p.Q*x,v)-d
            e0=max(abs(dc-cubic(x)+uv))
            e1=e2=0.
            for j in range(len(x)):
                e1=max(e1,abs(diff(lambda z:p.real(fld(z)[0]),x[j]).trace()-d[j]))
                e2=max(e2,np.max(abs(diff(cubic,x[j])-p.real(grad)[j])))
            assert e0<2.e-14 and max(e1,e2)<1.e-10
            print('Gaussian divergence',arm,expo,'visible cubic, identity, trace, gradient',max(abs(uv)),e0,e1,e2)
            if arm=='B':continue
            _,E,O,P,V=p.columns(x,fld)
            # Check e's constant and visible quadratic separately.
            u=cubic(x);z=p.z[15]
            a=u*(.5-z/4)+u**3/24
            T=(abs(x)**2-1/p.Q)@p.D[:,15]
            assert np.max(abs(E-(u*a-z/2+z*z/8+T)))<1e-15
            assert np.max(abs(O-(u*(1-z/2)+u**3/6)))<1e-15
            def vv(xx):
                v=p.columns(xx,fld)[4]
                return np.stack([p.real(v[:,:,k]) for k in range(v.shape[2])],2)
            e3=0.
            for j in range(len(x)):
                dv=diff(vv,x[j]).trace(axis1=0,axis2=1)
                col=gx[j]@vv(x[j:j+1])[0]-dv
                e3=max(e3,np.max(abs(col-P[j])))
            print('five interacting Stein columns, max error',e3)
            assert e3<1e-10
    assert np.max(abs(p.real(x)@p.real(x).T-(x@x.conj().T).real))<1e-13
def score_check():
    x,xi=fixture()
    for arm in 'AB':
        H=p.hidden(arm)
        D,dx,dz,V,R,F,W,alpha,kap,a=st.terms(x,xi,H)
        theta=st.theta(x)
        visible=theta*(~H)
        def rn(w):
            b=p.dot(w,xi)
            return np.exp(b[:,None]*np.array([1.,-1.])-.5*st.norm(w)[:,None])
        def exact(w):return (rn(w)-1)@np.array([[.5,.5],[.5,-.5]])
        assert max(abs(R-exact(theta)).flat)<1e-13
        assert max(abs(F-exact(visible)).flat)<1e-13
        kt,_=quad_vec(lambda u:rn(visible+u*a)@np.array([[.5,.5],[-.5,.5]]),0.,1.,epsabs=1.e-14,epsrel=1.e-14)
        assert max(abs(kt-kap).flat)<3e-14
        errors=[]
        for i in (np.argmin(D),np.argmax(D)):
            b=x[i];g=st.action(b[None])[2]
            z=b-st.h*g+st.sig*xi[i]
            def gate(t,s):
                _,V,G=st.action(np.broadcast_to(t,(123,123)))
                _,U,T=st.action(np.broadcast_to(s,(123,123)))
                return U-V+(st.norm(t-s+st.h*T)-st.norm(s-t+st.h*G))/(4*st.h)
            ex=diff(lambda v:gate(v,z),b)
            ez=diff(lambda v:gate(b,v),z)
            value=gate(b,z)
            Jb=p.fourier(np.eye(123))*H
            jac=Jb-st.h*st.hess(p.st.space(b[None]),Jb)
            w=np.broadcast_to(xi[i],jac.shape)
            ea=p.dot(w,jac*(~H))/st.sig
            if D[i]>0:ea-=p.real(Jb)@ex+p.real(jac*H)@ez
            errors.append([max(abs(ex-p.real(dx)[i])),max(abs(ez-p.real(dz)[i])),
                max(abs(value-D[i])),max(abs(ea-p.real(V)[i]))])
        assert np.max(errors)<5.e-9
        local=st.nodescore(x[0],xi,H)
        alpha=local[7]
        gram=np.column_stack((local[4],local[5],local[6],p.real(local[3])[:,61]))
        acc,atom,reject=st.gram(gram,alpha)
        assert reject>0
        # The centered branch and its quadratic moment at this discrete fixture.
        z=-(alpha@gram)/len(alpha)/reject
        P=gram*alpha[:,None]+z*(1-alpha)[:,None]
        X=(gram.T*alpha)@gram/len(alpha)+reject*np.outer(z,z)
        assert max(abs(P.mean(0)))<1e-14 and max(abs(X-acc-atom).flat)<1e-13
        print('gate and velocity',arm,'dx,dz,ratio,b',*np.max(errors,axis=0),'U',max(abs(kt-kap).flat),
              'fixture rejected probability',reject)
if __name__=='__main__':
    assert __debug__
    field_check()
    score_check()
