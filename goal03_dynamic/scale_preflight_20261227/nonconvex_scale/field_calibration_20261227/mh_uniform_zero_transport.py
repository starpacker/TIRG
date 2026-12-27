"""Physical accepted edge algebra after camera-invariant uniform-mode transport.
Deterministic R3 fixtures, no new physical paths.
"""
import numpy as np
from mh_local_affine_check import model,state,idx,h,g,field,logk,data,logq
zero=idx[(0,0,0)];e=np.zeros(123,complex);e[zero]=1
dot=lambda x,y:np.vdot(x,y).real
def f0(z):
    _,_,f=model(z);return f[zero].real
def cap_f0(z):
    _,_,f=model(z);return f[zero].real*min(1.,7.5/max(np.linalg.norm(f),1e-300))
def source_shift(Z):
    c=np.zeros(len(Z))
    for i in range(len(Z)-1):
        # self-loop stays exactly a self-loop; no candidate noise retained.
        c[i+1]=c[i]+(0. if np.array_equal(Z[i],Z[i+1]) else h*(cap_f0(Z[i])+cap_f0(Z[i+1]))/2)
    c-=c[-1]/2
    return c
def transform(Z,s):
    c=source_shift(Z)
    return Z+s*c[:,None]*e,c
def loggate(x,y):
    V,m=data(x,False);U,n=data(y,False)
    return V-U+logq(n,x)-logq(m,y)
def face(z1,z2,c1,c2):
    x=z1+c1*e;y=z2+c2*e;u=z1-c1*e;v=z2-c2*e
    d=z2-z1;dc=c2-c1
    _,Gx,fx=model(x);_,Gy,fy=model(y);_,Gu,fu=model(u);_,Gv,fv=model(v)
    assert np.linalg.norm(fx-fu)<1e-12 and np.linalg.norm(fy-fv)<1e-12
    fp=fx-fx[zero]*e;fq=fy-fy[zero]*e
    Gc=(Gx+Gu)/2;Gc2=(Gy+Gv)/2
    Dg=(Gx-Gu)/2;Dg2=(Gy-Gv)/2
    # Exact gate difference (the true nonlinear quartic gate).
    Lp=loggate(x,y);Lm=loggate(u,v)
    Z1=field(z1);Z2=field(z2);D=Z2-Z1
    gate_diff=h*(dot(Gc,Dg)-dot(Gc2,Dg2))+np.mean((Z1+Z2)*(3*D*D*dc+dc**3)+(c1+c2)*(D**3+3*D*dc*dc))/12
    assert abs(Lp-Lm-gate_diff)<2e-11
    # All fixtures uncapped; algebra uses full f0 here.
    assert abs(dc-h*(fx[zero].real+fy[zero].real)/2)<1e-12
    eta=h*(fy[zero].real-fx[zero].real)/2
    tilde=d+eta*e
    # Gaussian residuals no longer contain f0 itself.
    ep=y-x+h*(Gx-fx);em=u-v+h*(Gv-fv)
    assert np.linalg.norm(ep-(tilde+h*(Gx-fp)))<2e-12
    assert np.linalg.norm(em-(-tilde+h*(Gv-fq)))<2e-12
    # Combined accepted log ratio: potential telescoping, even norm boundary,
    # perpendicular work, odd-gradient difference, and actual gate kink.
    Vx=model(x)[0];Vy=model(y)[0];Vu=model(u)[0];Vv=model(v)[0]
    pot=(Vx+Vu-Vy-Vv)/2
    drift=-.5*dot(d,Dg-Dg2)-.5*eta*(Gc+Gc2+Dg-Dg2)[zero].real+.5*dc*(Dg+Dg2)[zero].real
    work=.5*dot(d,fp+fq)
    nb=h/2*(dot(Gc,fp)-dot(Gc2,fq))-h/4*(dot(fp,fp)-dot(fq,fq))
    gr=-h/2*(dot(Dg,Gc-fp)+dot(Dg2,Gc2-fq))
    kink=-.5*(abs(Lp)-abs(Lm))
    total=pot+drift+work+nb+gr+kink
    original=logk(x,y)-logk(v,u)
    assert abs(total-original)<3e-11,(total,original)
    return np.array([pot,drift,work,nb,gr,kink,gate_diff])
if __name__=='__main__':
    for scale in (.8,2.,4.,8.,16.,24.,28.):
        Z=np.array([state(scale*(1+.07*np.sin(i/3)),.3+.06*i)for i in range(17)])
        Z[4]=Z[3];Z[11]=Z[10]
        P,c=transform(Z,1);Q,cp=transform(Z,-1)
        assert max(abs(c))<=.06+1e-12
        assert np.max(abs(transform(Z[::-1],1)[0]-Q[::-1]))<1e-12
        assert np.max(abs(P[:,np.arange(123)!=zero]-Z[:,np.arange(123)!=zero]))<1e-12
        assert np.max(abs(transform(P,-1)[0]-Z))<1e-12
        out=[]
        for i in range(len(Z)-1):
            if np.array_equal(Z[i],Z[i+1]):
                assert c[i]==c[i+1]
                continue
            out.append(face(Z[i],Z[i+1],c[i],c[i+1]))
        out=np.array(out)
        print('actual R3 fixture scale',scale,'max shift',max(abs(c)),'max abs gate difference',max(abs(out[:,-1])),'signed terms',out[:,:6].sum(0))
    # Separate selected-pair map; component cap (not full-force dependent).
    from mh_bridge_shape_descriptor import ebasis
    for k in [(1,1,1),(0,0,2),(1,2,2)]:
      E=np.array(ebasis(k))
      def high_shift(Z,sign):
        force=np.array([np.real(E.conj()@model(x)[2])for x in Z])
        N=np.linalg.norm(force,axis=1)
        force*=np.minimum(1.,7.5/np.maximum(N,1e-300))[:,None]
        cc=np.zeros((len(Z),2))
        for j in range(len(Z)-1):
          cc[j+1]=cc[j]+(0 if np.array_equal(Z[j],Z[j+1])else h/2*(force[j]+force[j+1]))
        cc-=cc[-1]/2
        return Z+sign*cc@E,cc
      Z=np.array([state(22*(1+.07*np.sin(i/3)),.3+.06*i)for i in range(17)])
      Z[4]=Z[3];Z[11]=Z[10]
      P,c=high_shift(Z,1);Q,_=high_shift(Z,-1)
      assert np.max(abs(high_shift(P,-1)[0]-Z))<1e-12
      assert np.max(abs(high_shift(Z[::-1],1)[0]-Q[::-1]))<1e-12
      dif=np.max([np.linalg.norm(E.conj()@(model(x)[2]-model(y)[2]))for x,y in zip(Z,P)])
      assert dif<1e-12
      print('one high-pair exact transport',k,'max component force change',dif,'max shift',np.max(np.linalg.norm(c,axis=1)))
