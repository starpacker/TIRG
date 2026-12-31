"""R96 exact stationary current Cauchy-bound expression, crossfit pure-q gauge.
Existing static archives only. Primary R8 fine K=.5 with R95 compact h; cube .35 secondary.
"""
import json,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre,roots_hermitenorm
from numpy.polynomial import Polynomial
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';ns={'__file__':str(p)};exec(p.read_text().split('\nrows=[]')[0],ns)
old=ns['old'];new=ns['new'];m0=old['m0']
r83=json.loads((p.parent/'RESULT.json').read_text());r92=json.loads((wd/'tirg_r92_qcurrent_bound/RESULT.json').read_text())
M=3.;psi=Polynomial([1,0,-1/M**2])**4
def vals(z,R,k2,hi):
    n=z.shape[-1];q=z[...,n//2].real/np.sqrt(R);x2=abs(z[...,hi])**2/R;lam=(9*k2[hi]+m0)/R**2+q[...,None]**2/6
    return np.stack([q,np.sum(x2/lam,axis=-1),np.sum(x2/lam**2,axis=-1)],axis=-1)
def gaussian_cond(q,R,k2,hi):
    v=1/(R*(9*k2[hi]+m0));lam=(9*k2[hi]+m0)/R**2+q[...,None]**2/6
    m=np.stack([np.sum(v/lam,axis=-1),np.sum(v/lam**2,axis=-1)],axis=-1)
    return m,v,lam
def coeff(train,R,k2,hi):
    q=train[...,0];W=train[...,1:];m,_,_=gaussian_cond(q,R,k2,hi)
    z=q*np.sqrt(R*m0);X=np.stack([np.ones_like(z),z,z*z],axis=-1)
    return np.linalg.lstsq(X.reshape(-1,3),(W-m).reshape(-1,2),rcond=None)[0]
def exact_res(q,R,k2,hi,c):
    _,v,lam=gaussian_cond(q,R,k2,hi);z=q*np.sqrt(R*m0)
    pred=np.stack([np.ones_like(z),z,z*z],axis=-1)@c
    raw2=np.stack([pred[...,0]**2+2*np.sum((v/lam)**2,axis=-1),pred[...,1]**2+2*np.sum((v/lam**2)**2,axis=-1)],axis=-1)
    return pred,v,lam,raw2
def resid(A,R,k2,hi,c):
    q=A[...,0];z=q*np.sqrt(R*m0);m,_,_=gaussian_cond(q,R,k2,hi);pred=np.stack([np.ones_like(z),z,z*z],axis=-1)@c
    return A[...,1:]-m-pred
def h_fit(Y,ref,p,R,cv,ng=160):
    mu=p['mean'];s=np.sqrt(p['chi']/R**3)
    z=(Y[...,0]-mu)/s;zg=(ref[...,0]-mu)/s
    nodes,w=roots_legendre(ng);z0=M*nodes;q0=mu+s*z0;sr=1/np.sqrt(R*m0)
    wg=M*w*s/(np.sqrt(2*np.pi)*sr)*np.exp(-.5*(q0/sr)**2)
    def moments(z):return np.array([np.mean(np.where(abs(z)<M,psi(z),0.)*z**k)for k in range(7)])
    mm=moments(z)
    if cv:mm=mm-moments(zg)+np.array([np.sum(wg*psi(z0)*z0**k)for k in range(7)])
    gg=np.array([[mm[i+j]for j in range(3)]for i in range(3)]);c=np.linalg.solve(gg,mm[3:6]);h=psi*Polynomial([-c[0],-c[1],-c[2],1]);H=mm[6]-mm[3:6]@c
    assert H>0
    return h,mu,s,H,q0,wg
def kfun(q,h,mu,s):
    z=(q-mu)/s;hh=np.where(abs(z)<M,h(z),0.);hp=np.where(abs(z)<M,h.deriv()(z),0.)
    return hh+q/s*hp,hh*q*q/3
def evaluate(A,h,mu,s,R,k2,hi,c):
    r=resid(A,R,k2,hi,c);k1,k2x=kfun(A[...,0],h,mu,s)
    f=-1.5*(k1*r[...,0]-k2x*r[...,1])
    return np.mean(f*f),np.mean(r*r,axis=(0,1))
def exact_weighted(q0,wg,h,mu,s,R,k2,hi,c):
    pred,v,lam,_=exact_res(q0,R,k2,hi,c);k1,k2x=kfun(q0,h,mu,s);alpha=k1[:,None]/lam-k2x[:,None]/lam**2
    e=2*np.sum((v*alpha)**2,axis=-1)+(k1*pred[:,0]-k2x*pred[:,1])**2
    return 2.25*float(np.dot(wg,e))
def compute(Y,ref,p,qcap,R,k2,hi,gcoef,cv,idx):
    # pooled h or root h fitted to same descriptive moments as R95; crossfit only gauge.
    h,mu,s,H,q0,wg=h_fit(Y[:,idx],ref[:,idx],p,R,cv)
    u=qcap['V_current_upper_point'];v=[];rawr=[];cvrs=[]
    for r in (0,1):
        sel=[i for i in idx if i//4==r]
        if not sel:continue
        c=gcoef[r]
        a,b=evaluate(Y[:,sel],h,mu,s,R,k2,hi,c);aa,bb=evaluate(ref[:,sel],h,mu,s,R,k2,hi,c)
        ex=exact_weighted(q0,wg,h,mu,s,R,k2,hi,c)
        nodes,weights=roots_hermitenorm(96);qref=nodes/np.sqrt(R*m0)
        _,_,_,res2=exact_res(qref,R,k2,hi,c);er=weights@res2/np.sqrt(2*np.pi)
        v.extend([a-aa+ex if cv else a]*len(sel));rawr.extend([b]*len(sel));cvrs.extend([b-bb+er if cv else b]*len(sel))
    f2=float(np.mean(v));rr=np.mean(cvrs,axis=0)
    return {'F_residual_square':f2,'current_cap_expr_V':u,'den':s**3*H,'J_upper_point':float(np.sqrt(u/R**3*f2)/(s**3*H)) if min(u,f2)>=0 else None,
            'W_residual_variance':rr.tolist(),'W_RMS_times_R3half':(np.sqrt(np.maximum(rr,0))*R**1.5).tolist(),
            'W_RMS_over_s2half':(np.sqrt(np.maximum(rr,0))/s**2.5).tolist(),'conditional_rms_descriptive_only':True}
rows=[]
for R in (3,4,5,8):
    keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    his=[('sphere_.5',k2>(R/2)**2),('cube_.35',np.max(abs(keys),axis=1)>.35*R)]
    dat={n:[] for n,_ in his};refs={n:[] for n,_ in his}
    for seed in old['seeds'][R] if R<8 else new['seeds'][R]:
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        x=np.load(f)['snapshots']
        for n,hi in his:
            refs[n].append(vals(ref,R,k2,hi));dat[n].append([vals(x[j],R,k2,hi)for j in (0,1)])
        del x,ref
    for j in (0,1):
        lev=['coarse','fine'][j];p=next(x for x in r83['rows']if x['R']==R and x['level']==lev);cap=next(x for x in r92['rows']if x['R']==R and x['level']==lev)
        for n,hi in his:
            Y=np.concatenate([x[j]for x in dat[n]],axis=1);ref=np.concatenate(refs[n],axis=1)
            cs=[coeff(Y[:,4:],R,k2,hi),coeff(Y[:,:4],R,k2,hi)]
            ss={}
            for name in ('raw','cv'):
                a=p['stats'][name];b=cap['stats'][name];cv=name=='cv'
                pp=compute(Y,ref,a['pooled'],b['pooled'],R,k2,hi,cs,cv,list(range(8)))
                rt=[compute(Y,ref,a['roots'][r],b['roots'][r],R,k2,hi,cs,cv,list(range(4*r,4*r+4)))for r in (0,1)]
                ss[name]={'pooled':pp,'roots':rt}
            rows.append({'R':R,'level':lev,'band':n,'crossfit_coeff':np.array(cs).tolist(),'stats':ss})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'actual stationary Cauchy bound expression, finite-burn CV/raw heldout pure q gauge dispersion; no certified population upper','rows':rows},indent=2))
