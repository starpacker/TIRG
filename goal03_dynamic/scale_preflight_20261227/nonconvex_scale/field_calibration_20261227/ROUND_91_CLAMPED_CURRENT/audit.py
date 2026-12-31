"""R91 static trial-Poisson exact ledger. Actual unordered archive, no integrations.
K=.5 frozen R84 boundary; Gaussian cavity is only a trial operator.
"""
import json,math,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.fft import irfftn,rfftn,next_fast_len
from scipy.special import roots_hermitenorm
from numpy.polynomial import Polynomial
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';ns={'__file__':str(p)};exec(p.read_text().split('\nrows=[]')[0],ns)
old=ns['old'];new=ns['new'];a=ns['a'];m0=old['m0']
r83=json.loads((p.parent/'RESULT.json').read_text());r84=json.loads((wd/'tirg_r84_screening_shells/RESULT.json').read_text())
def terms(q,X2,XR,bq,keys2,R,tau,field,ref=False):
    """X2 per high mode. XR=Re X* (b+lambda X), bq joint if reference provided separately."""
    D=1/R**3;kap2=keys2/R**2;lam0=9*kap2+m0/R**2
    lam=lam0[None,:]+q[:,None]**2/6
    lp=q[:,None]/3
    if ref:
        # analytic joint E[bq |X_k|²|q] placed in bq (matrix), E[|X_k|²] in X2.
        BX=bq
    else: BX=bq[:,None]*X2
    f=3*q*X2.sum(axis=-1);c=3*q*D*np.sum(1/lam,axis=-1);rr=3*q*np.sum(XR/lam,axis=-1)
    Q=q[:,None]**np.arange(4)
    J=[]
    for j in range(4):
        w=q[:,None]**(j+1);wp=(j+1)*q[:,None]**j
        wpp=np.zeros_like(w) if j==0 else (j+1)*j*q[:,None]**(j-1)
        du=-1.5*(wp/lam-w*lp/lam**2)
        ddu=-1.5*(wpp/lam-2*wp*lp/lam**2-w/(3*lam**2)+2*w*lp**2/lam**3)
        J.append(np.sum(BX*du+D*X2*ddu,axis=-1))
    return np.stack([Q*f[:,None],Q*c[:,None],Q*rr[:,None],np.stack(J,axis=-1)],axis=1)
def moments(z,R,keys,k2,tau,F):
    x=z/np.sqrt(R);n=len(keys);P=next_fast_len(4*R+1);zi=n//2
    pos=keys[:,2]>=0;neg=np.flatnonzero(~pos);co=tuple((keys[pos]%P)[:,i] for i in range(3))
    fl=x.reshape(-1,n);high=k2>(R/2)**2;out=[]
    def field(f):
        d=np.zeros((len(f),P,P,P//2+1),complex);d[:,co[0],co[1],co[2]]=f[:,pos]
        return irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3
    def read(y):
        aa=rfftn(y,axes=(-3,-2,-1))/P**3;d=np.empty((len(y),n),complex);d[:,pos]=aa[:,co[0],co[1],co[2]];d[:,neg]=d[:,n-1-neg].conj()
        return d
    for j in range(0,len(fl),16):
        f=fl[j:j+16];q=f[:,zi].real;phi=field(f);cub=read(phi**3);G=np.zeros_like(phi)
        for k in range(3):
            g=field(f*(1j*keys[:,k]/R));G+=g*g
        dr=read(G);bq=F-tau*q-cub[:,zi].real/18+a*dr[:,zi].real
        residual=(m0/R**2+q[:,None]**2/6-tau)*f[:,high]-cub[:,high]/18+a*dr[:,high]
        X2=abs(f[:,high])**2;XR=(f[:,high].conj()*residual).real
        out.extend(terms(q,X2,XR,bq,k2[high],R,tau,F))
    return np.array(out).reshape(*x.shape[:-1],4,4).mean(0)
def exact(R,k2,tau,F,ng=96):
    D=1/R**3;hi=k2>(R/2)**2;vv=1/(R*(9*k2+m0));v=vv[hi]
    A=vv[k2>0].sum();G=(vv*k2/R**2).sum()
    x,w=roots_hermitenorm(ng);q=x/np.sqrt(R*m0);wg=w/np.sqrt(2*np.pi)
    X2=np.broadcast_to(v,(ng,len(v)));XR=X2*(m0/R**2-tau-A/6)
    bar=F-tau*q-q**3/18-q*A/6+a*G
    BX=bar[:,None]*v[None,:]-(q[:,None]/3)*v[None,:]**2+2*a*(k2[hi]/R**2)[None,:]*v[None,:]**2
    return np.tensordot(wg,terms(q,X2,XR,BX,k2[hi],R,tau,F,ref=True),axes=1)
def summary(M,p,R):
    mu=p['mean'];s=np.sqrt(p['chi']/R**3);c=p['c'];z=Polynomial([-mu/s,1/s]);h=z**3-c[2]*z*z-c[1]*z-c[0]
    den=s**3*p['hvar'];v=M.mean(0)@h.coef/den
    f,cv,res,J=v*(-np.array([1,1,1,-1]))
    return {'T_direct':f,'T_cavity':cv,'T_interaction_residual':res,'T_q_current_generator':J,'T_sum':cv+res+J,'stationarity_closure':f-cv-res-J}
rows=[]
for R in (3,4,5,8):
    keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    params=(old if R<8 else new)['params'][R];tau=params[0]/R**2;F=params[1]/R**2.5
    dat=[];refs=[]
    for seed in old['seeds'][R] if R<8 else new['seeds'][R]:
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(moments(ref,R,keys,k2,tau,F));del ref
        x=np.load(f)['snapshots'];dat.append([moments(x[j],R,keys,k2,tau,F) for j in (0,1)]);del x
    ref=np.concatenate(refs);ee=exact(R,k2,tau,F);check=exact(R,k2,tau,F,ng=128)
    assert np.max(abs(ee-check))<1e-10
    for j in (0,1):
        Y=np.concatenate([x[j]for x in dat]);lev=['coarse','fine'][j];p=next(r for r in r83['rows']if r['R']==R and r['level']==lev)
        pp=next(r for r in r84['rows']if r['R']==R and r['level']==lev);cut=int(np.floor(R**2/4+1e-10));i=pp['cut_n2'].index(cut)
        stats={}
        for name,M in [('raw',Y),('cv',Y-ref+ee)]:
            s=p['stats'][name]
            a0=summary(M,s['pooled'],R);prior=pp['stats'][name]['pooled']['cumulative_parts'];a0['prior_R84_direct']=prior[-1][0]-prior[i][0]
            assert abs(a0['T_direct']-a0['prior_R84_direct'])<1e-8
            stats[name]={'pooled':a0,'roots':[summary(M[t:t+4],s['roots'][t//4],R)for t in (0,4)],'leave_one':[summary(np.delete(M,t,axis=0),s['leave_one'][t],R)for t in range(8)]}
        rows.append({'R':R,'level':lev,'reference_quad_maxdiff':float(np.max(abs(ee-check))),'stats':stats})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'static exact trial Poisson decomposition in true stationary law; finite-burn point estimates, no physical integration and no time order','rows':rows},indent=2))
