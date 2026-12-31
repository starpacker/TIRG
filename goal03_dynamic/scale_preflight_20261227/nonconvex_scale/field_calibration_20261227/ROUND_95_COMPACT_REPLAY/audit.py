"""Pre-fixed compact witness psi=(1-z²/9)_+^4; K=.5, same R91 trial/gauge.
No new physics or actual time order. Primary R8 fine CV; all scales/levels/raw/roots/LOO.
"""
import sys,math,json,hashlib
from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial
from scipy.fft import irfftn,rfftn,next_fast_len
from scipy.special import roots_legendre
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';ns={'__file__':str(p)};exec(p.read_text().split('\nrows=[]')[0],ns)
old=ns['old'];new=ns['new'];a=ns['a'];m0=old['m0'];r83=json.loads((p.parent/'RESULT.json').read_text())
# fixed support/weight before data read:
M=3.;psi=Polynomial([1,0,-1/M**2])**4
def prep(z,R,keys,k2,tau,F):
    x=z/np.sqrt(R);n=len(keys);P=next_fast_len(4*R+1);zi=n//2;hi=k2>(R/2)**2;lo=(k2>0)&~hi
    pos=keys[:,2]>=0;neg=np.flatnonzero(~pos);co=tuple((keys[pos]%P)[:,i]for i in range(3))
    fl=x.reshape(-1,n);out=[];D=1/R**3;kap2=k2[hi]/R**2;l0=9*kap2+m0/R**2;v=D/l0
    def field(f):
        d=np.zeros((len(f),P,P,P//2+1),complex);d[:,co[0],co[1],co[2]]=f[:,pos]
        return irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3
    def read(y):
        aa=rfftn(y,axes=(-3,-2,-1))/P**3;d=np.empty((len(y),n),complex);d[:,pos]=aa[:,co[0],co[1],co[2]];d[:,neg]=d[:,n-1-neg].conj();return d
    for j in range(0,len(fl),16):
        f=fl[j:j+16];q=f[:,zi].real;phi=field(f);cub=read(phi**3);G=np.zeros_like(phi)
        for k in range(3):
            g=field(f*(1j*keys[:,k]/R));G+=g*g
        dr=read(G);pow=abs(f)**2
        bq=F-tau*q-cub[:,zi].real/18+a*dr[:,zi].real
        A=pow[:,k2>0].sum(-1);AH=pow[:,hi].sum(-1);GH=(pow[:,hi]*kap2).sum(-1);gtot=dr[:,zi].real
        C=cub[:,zi].real-q**3-3*q*A
        yl=f.copy();yl[:,~lo]=0;cl=np.mean(field(yl)**3,axis=(-1,-2,-3));CH=C-cl
        B=3*q*A+C-18*a*gtot;BH=3*q*AH+CH-18*a*GH
        lam=l0[None,:]+q[:,None]**2/6;lp=q[:,None]/3
        rr=(m0/R**2+q[:,None]**2/6-tau)*f[:,hi]-cub[:,hi]/18+a*dr[:,hi]
        cage=3*q*D*np.sum(1/lam,axis=-1);res=3*q*np.sum((f[:,hi].conj()*rr).real/lam,axis=-1)
        xx=pow[:,hi]-v
        # reference-centered gauge u, compute q derivatives treating Y fixed:
        u=-1.5*q*np.sum(xx/lam,axis=-1)
        up=-1.5*np.sum(xx*(1/lam-q[:,None]*lp/lam**2),axis=-1)
        upp=-1.5*np.sum(xx*(-2*lp/lam**2-q[:,None]/(3*lam**2)+2*q[:,None]*lp**2/lam**3),axis=-1)
        out.extend(np.stack([q,B,BH,3*q*AH,cage,res,bq*up+D*upp,bq*u+2*D*up,D*u],axis=-1))
    return np.array(out).reshape(*x.shape[:-1],9)
def exact_given_q(q,R,k2,tau,F):
    D=1/R**3;hi=k2>(R/2)**2;vfull=1/(R*(9*k2+m0));v=vfull[hi];kap=k2[hi]/R**2
    A=vfull[k2>0].sum();G=(vfull*k2/R**2).sum();AH=v.sum();GH=(v*kap).sum()
    l0=9*kap+m0/R**2;lam=l0[None,:]+q[:,None]**2/6;lp=q[:,None]/3
    B=3*q*A-18*a*G;BH=3*q*AH-18*a*GH;f=3*q*AH;c=3*q*D*np.sum(1/lam,axis=-1)
    res=3*q*(m0/R**2-tau-A/6)*np.sum(v[None,:]/lam,axis=-1)
    # Reference-centered u: conditional E u,E u',E u'' zero; only covariance with bq remains.
    bx=(-q[:,None]/3 +2*a*kap[None,:])*v[None,:]**2
    A0=-1.5*np.sum(bx*(1/lam-q[:,None]*lp/lam**2),axis=-1)
    A1=-1.5*q*np.sum(bx/lam,axis=-1)
    return np.stack([q,B,BH,f,c,res,A0,A1,np.zeros_like(q)],axis=-1)
def calc(Y,Zg,p,R,k2,tau,F,cv,ng=160):
    mu=p['mean'];s=np.sqrt(p['chi']/R**3);D=1/R**3
    zz=(Y[...,0]-mu)/s
    if cv:
        zg=(Zg[...,0]-mu)/s;nodes,w=roots_legendre(ng)
        z0=M*nodes;q0=mu+s*z0;sref=1/np.sqrt(R*m0)
        wg=M*w*s/(np.sqrt(2*np.pi)*sref)*np.exp(-.5*(q0/sref)**2)
        Eg=exact_given_q(q0,R,k2,tau,F)
    def weight(z): return np.where(abs(z)<M,psi(z),0.)
    def moments(z):return np.stack([weight(z)*z**k for k in range(7)],-1).mean(axis=(0,1))
    mm=moments(zz)
    if cv: mm=mm-moments(zg)+np.array([np.sum(wg*weight(z0)*z0**k) for k in range(7)])
    gg=np.array([[mm[i+j] for j in range(3)]for i in range(3)]);c=np.linalg.solve(gg,mm[3:6]);p3=Polynomial([-c[0],-c[1],-c[2],1])
    H=mm[6]-mm[3:6]@c;d=s**3*H
    if H<=0:raise ValueError('compact Gram failed')
    ph=psi*p3
    def evaluate(A,z):
        h=np.where(abs(z)<M,ph(z),0.);hp=np.where(abs(z)<M,ph.deriv()(z),0.);hpp=np.where(abs(z)<M,ph.deriv(2)(z),0.)
        J=A[...,6]*h+A[...,7]*hp/s+A[...,8]*hpp/s**2
        return np.concatenate([h[...,None]*A[...,1:6],J[...,None],hp[...,None]],axis=-1)
    v=evaluate(Y,zz).mean(axis=(0,1))
    if cv:v=v-evaluate(Zg,zg).mean(axis=(0,1))+np.tensordot(wg,evaluate(Eg,z0),axes=1)
    T,BH,f,cav,r,J= v[:6]/d*np.array([-1,-1,-1,-1,-1,1])
    target=1-18*D*v[6]/(s**4*H)
    return {'mu':mu,'s':s,'H_compact':H,'T_total':T,'T_high':BH,'T_low':T-BH,'T_qA_high':f,'T_cavity':cav,'T_interaction':r,'T_current_centered':J,'qA_closure':f-cav-r-J,'T_stationary_target':target,'full_stationarity_closure':T-target,'Gram_condition':np.linalg.cond(gg)}
rows=[]
for R in (3,4,5,8):
    keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    p=(old if R<8 else new)['params'][R];tau=p[0]/R**2;F=p[1]/R**2.5
    dat=[];refs=[]
    for seed in old['seeds'][R] if R<8 else new['seeds'][R]:
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(prep(ref,R,keys,k2,tau,F));del ref
        x=np.load(f)['snapshots'];dat.append([prep(x[j],R,keys,k2,tau,F)for j in (0,1)]);del x
    Zg=np.concatenate(refs,axis=1)
    for j in (0,1):
        Y=np.concatenate([x[j]for x in dat],axis=1);lev=['coarse','fine'][j];r=next(v for v in r83['rows']if v['R']==R and v['level']==lev);stats={}
        for name in ('raw','cv'):
            p=r['stats'][name];cv=(name=='cv')
            def calc0(y,z,p0):return calc(y,z,p0,R,k2,tau,F,cv)
            pooled=calc0(Y,Zg,p['pooled'])
            if cv:
                check=calc(Y,Zg,p['pooled'],R,k2,tau,F,True,ng=220)
                assert max(abs(check[k]-pooled[k]) for k in check)<1e-7
            stats[name]={'pooled':pooled,'roots':[calc0(Y[:,i:i+4],Zg[:,i:i+4],p['roots'][i//4])for i in (0,4)],'leave_one':[calc0(np.delete(Y,i,axis=1),np.delete(Zg,i,axis=1),p['leave_one'][i])for i in range(8)]}
        rows.append({'R':R,'level':lev,'stats':stats})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'fixed compact weight psi=(1-z²/9)_+^4, K=.5, centered R91 trial; all unordered static archives, no physics or chronology, descriptive only','rows':rows},indent=2))
