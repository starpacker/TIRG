"""Joint hidden odd-k_z block transport, exact implicit linear map.
Deterministic true-R3 kernel identity tests only (no acquired trajectories)."""
import numpy as np
from mh_local_affine_check import model,state,idx,wave,K,h,g,data,logq,logk,field,restrict
from mh_bridge_shape_descriptor import ebasis
H=[tuple(k)for k in wave if k[2]%2]
E=np.array([e for k in H if k>tuple(-i for i in k) for e in ebasis(k)])
d=E.shape[0];assert d==52
assert np.max(abs(E.conj()@E.T-np.eye(d)))<1e-12
cap=16.
def split(x):
    z=(E.conj()@x).real
    return x-z@E,z
def matrices(X):
    L=[];rest=[];parts=[]
    for x in X:
        v,z=split(x);parts.append(z);rest.append(v)
        # df on odd-k_z subspace, depends only on even complement.
        G=[field(3j*wave[:,j]*v) for j in range(3)]
        columns=[]
        for e in E:
            B=[field(3j*wave[:,j]*e)for j in range(3)]
            columns.append((E.conj()@ (2*g*restrict(sum(a*b for a,b in zip(G,B))))).real)
        l=np.array(columns).T
        assert abs(np.trace(l))<1e-11
        assert np.linalg.norm(l@z-(E.conj()@model(x)[2]).real)<1e-10 # exact linear odd block
        assert np.linalg.norm(l,'fro')**2 <= .864*sum(K*abs(v)**2)+1e-9
        l*=min(1.,cap/max(np.linalg.norm(l,'fro'),1e-300))
        L.append(l)
    return np.array(L),np.array(rest),np.array(parts)
def compress(X):
    blocks=[X[0]];which=[0]
    for x in X[1:]:
        if not np.array_equal(x,blocks[-1]):blocks.append(x)
        which.append(len(blocks)-1)
    return np.array(blocks),np.array(which)
def path_maps(L):
    """Aplus, Aminus such that Aminus xminus=Aplus xplus."""
    m=len(L)-1;B=np.eye(d)[None,:,:]+h*L
    if m==0:
        return np.eye(d),np.eye(d)
    plus=np.eye((m+1)*d)*0;minus=plus.copy()
    eye=np.eye(d)
    plus[:d,:d]=minus[:d,:d]=eye
    plus[:d,m*d:]=minus[:d,m*d:]=eye
    for i in range(m):
        row=slice((i+1)*d,(i+2)*d);src=slice(i*d,(i+1)*d);dest=slice((i+1)*d,(i+2)*d)
        plus[row,src]=-B[i];plus[row,dest]=eye
        minus[row,src]=-eye;minus[row,dest]=B[i+1]
    return plus,minus
def transform(Z):
    blocks,which=compress(Z)
    L,rest,z=matrices(blocks)
    Aplus,Aminus=path_maps(L)
    # For xplus=z+c,xminus=z-c, Aminus(z-c)=Aplus(z+c).
    c=np.linalg.solve(Aminus+Aplus,(Aminus-Aplus)@z.ravel()).reshape(z.shape)
    plus=rest+(z+c)@E;minus=rest+(z-c)@E
    # exact determinant ratio Jplus/Jminus = det(Aminus)/det(Aplus).
    sp,lp=np.linalg.slogdet(Aplus);sm,lm=np.linalg.slogdet(Aminus)
    assert sp==sm and abs(sp)==1
    # Independent small-dimension block-product determinant.
    B=np.eye(d)[None,:,:]+h*L
    PP=np.eye(d);PM=np.eye(d)
    for i in range(len(L)-1):PP=B[i]@PP;PM=PM@B[i+1]
    jratio=np.linalg.slogdet(np.eye(d)+PM)[1]-np.linalg.slogdet(np.eye(d)+PP)[1]
    assert abs(lm-lp-jratio)<2e-10
    if len(c)>1:assert np.max(abs(c[0]+c[-1]))<1e-11
    return plus[which],minus[which],c[which],jratio,L,which
def check(amp):
    Z=np.array([state(amp*(1+.04*np.sin(i/4)),.3+.06*i)for i in range(17)])
    Z[4]=Z[3];Z[11]=Z[10]
    Xp,Xm,c,jratio,L,which=transform(Z)
    Rplus,Rminus,_,rjr,_,_=transform(Z[::-1])
    assert np.max(abs(Rplus-Xm[::-1]))<1e-11
    assert np.max(abs(Rminus-Xp[::-1]))<1e-11
    assert abs(jratio+rjr)<1e-10
    assert np.max(abs(Xp[:,wave[:,2]%2==0]-Z[:,wave[:,2]%2==0]))<1e-12
    assert np.max(abs(Xm[:,wave[:,2]%2==0]-Z[:,wave[:,2]%2==0]))<1e-12
    # Original active proposal residuals along each accepted H edge.
    worst=0.;work=0.;gd=0.
    for i in range(len(Z)-1):
        if which[i]==which[i+1]:
            assert np.array_equal(Xp[i],Xp[i+1]) and np.array_equal(Xm[i],Xm[i+1]);continue
        j=i+1
        _,Gp,fp=model(Xp[i]);_,Gm,fm=model(Xm[j])
        fpH=(E.conj()@fp).real;fmH=(E.conj()@fm).real
        hfp=L[which[i]]@(E.conj()@Xp[i]).real
        hfm=L[which[j]]@(E.conj()@Xm[j]).real
        # No uncapped claim outside selected matrix cap.
        dc=c[j]-c[i]
        assert np.max(abs(dc-h/2*(hfp+hfm)))<1e-12
        delta=(E.conj()@(Z[j]-Z[i])).real
        td=delta+h/2*(hfm-hfp)
        ep=(E.conj()@(Xp[j]-Xp[i]+h*(Gp-fp))).real
        em=(E.conj()@(Xm[i]-Xm[j]+h*(Gm-fm))).real
        assert np.max(abs(ep-(td+h*((E.conj()@Gp).real+hfp-fpH))))<2e-12
        assert np.max(abs(em-(-td+h*((E.conj()@Gm).real+hfm-fmH))))<2e-12
        worst=max(worst,np.linalg.norm(hfp-fpH),np.linalg.norm(hfm-fmH))
        work+=logk(Xp[i],Xp[j])-logk(Xm[j],Xm[i])
    print('fixture',amp,'odd block dimension',d,'max shift',np.max(np.linalg.norm(c,axis=1)),
          'max L frob',max(map(np.linalg.norm,L)),'max force cap residual',worst,'log J+/J-',jratio,'accepted log ratio',work)
if __name__=='__main__':
    for amp in (4.,16.,24.,28.):check(amp)

# Optional volume-balanced pairing. At fixed even history and flags,
# log-scale is solely a function of L and is odd under reversal.
for amp in (16.,28.):
 Z=np.array([state(amp*(1+.04*np.sin(i/4)),.3+.06*i)for i in range(17)])
 Z[4]=Z[3];Z[11]=Z[10]
 Xp,Xm,c,jratio,L,which=transform(Z)
 blocks,_=compress(Z)
 D=d*len(blocks);gamma=jratio/(2*D)
 hp=np.array([(E.conj()@x).real for x in Xp]);hm=np.array([(E.conj()@x).real for x in Xm])
 P=Xp+np.expm1(-gamma)*hp@E;Q=Xm+np.expm1(gamma)*hm@E
 rp,rm,_,rjr,_,_=transform(Z[::-1])
 rbal=rp+np.expm1(-rjr/(2*D))*np.array([(E.conj()@x).real for x in rp])@E
 assert np.max(abs(rbal-Q[::-1]))<1e-11 and abs(jratio-2*D*gamma)<1e-15
 # Direct hidden drift remains canceled up to the explicitly known scalar
 # on the common kinetic residual; passive G nonlinear remains separate.
 for i in range(len(Z)-1):
  if which[i]==which[i+1]:continue
  j=i+1
  # Use capped L in check; exact linearity means cap exception only.
  rp=(hp[j]-hp[i])-h*L[which[i]]@hp[i]
  rm=(hm[i]-hm[j])-h*L[which[j]]@hm[j]
  assert np.linalg.norm(rp+rm)<1e-12
  y=(E.conj()@(P[j]-P[i])).real-h*L[which[i]]@((E.conj()@P[i]).real)
  x=(E.conj()@(Q[i]-Q[j])).real-h*L[which[j]]@((E.conj()@Q[j]).real)
  assert max(np.linalg.norm(y-np.exp(-gamma)*rp),np.linalg.norm(x-np.exp(gamma)*rm))<1e-12
 print('volume-balance fixture',amp,'log scale',gamma,'Jacobian ratio exactly1')
