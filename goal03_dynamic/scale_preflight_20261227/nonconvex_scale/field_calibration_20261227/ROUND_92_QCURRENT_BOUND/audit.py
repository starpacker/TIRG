"""R92 actual zero-mode static Fisher/current identity ingredients; no time order/integration."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from scipy.fft import irfftn,rfftn,fftn,ifftn,next_fast_len
from scipy.special import roots_hermitenorm
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';ns={'__file__':str(p)};exec(p.read_text().split('\nrows=[]')[0],ns)
old=ns['old'];new=ns['new'];a=ns['a'];m0=old['m0']
def moments(z,R,keys,k2,tau,F):
    x=z/np.sqrt(R);n=len(keys);P=next_fast_len(4*R+1);zi=n//2;pos=keys[:,2]>=0;neg=np.flatnonzero(~pos)
    co=tuple((keys[pos]%P)[:,i]for i in range(3));fl=x.reshape(-1,n);out=[]
    for j in range(0,len(fl),16):
        f=fl[j:j+16];q=f[:,zi].real;d=np.zeros((len(f),P,P,P//2+1),complex);d[:,co[0],co[1],co[2]]=f[:,pos]
        phi=irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3
        power=abs(f)**2;A=power.sum(-1);G=(power*k2/R**2).sum(-1)
        ph2=phi*phi;C3=np.mean(ph2*phi,axis=(-1,-2,-3));Q=np.mean(ph2**2,axis=(-1,-2,-3))
        aa=rfftn(ph2,axes=(-3,-2,-1))/P**3;pp=np.empty_like(f);pp[:,pos]=aa[:,co[0],co[1],co[2]];pp[:,neg]=pp[:,n-1-neg].conj();Qp=(abs(pp)**2).sum(-1)
        bq=F-tau*q-C3/18+a*G
        out.extend(np.stack([q,q*q,A,Q,Qp,G,bq,bq*bq,q*bq],axis=-1))
    return np.array(out).reshape(*x.shape[:-1],9).mean(0)
def exact(R,keys,k2,tau,F):
    D=1/R**3;v=1/(R*(9*k2+m0));zi=len(v)//2;s2=v[zi];w=v.copy();w[zi]=0;kap=k2/R**2
    A=w.sum();G=(w*kap).sum();va=2*np.sum(w*w);vg=2*np.sum(w*w*kap*kap);cov=2*np.sum(w*w*kap)
    P=next_fast_len(4*R+1);co=tuple((keys%P)[:,i]for i in range(3))
    def conv(vec,k):
        y=np.zeros((P,)*3);y[co]=vec
        return ifftn(fftn(y)**k).real[co]
    vc=6*conv(w,3)[zi];Qp=2*conv(v,2).sum()+v.sum()**2
    x,gh=roots_hermitenorm(96);q=x*np.sqrt(s2);ww=gh/np.sqrt(2*np.pi)
    bar=F-tau*q-q**3/18-q*A/6+a*G
    cb=bar*bar+q*q*va/36+vc/324+a*a*vg-a*q*cov/3
    return np.array([0.,s2,v.sum(),3*v.sum()**2,Qp,G,np.dot(ww,bar),np.dot(ww,cb),np.dot(ww,q*bar)])
def summary(M,R,tau):
    q,q2,Z,Q,Qp,G,b,b2,qb=M.mean(0);D=1/R**3;s=q2-q*q;C=tau+Z/6;B=tau*tau+tau*Z/3+Qp/36
    # Any negative B estimate reflects finite-burn CV sample, not a physical bound.
    Icap=(C+np.sqrt(B))/2
    W=R**3*b2-2*C+Icap
    lower=R**3*b2-2*C+D/s
    return {'chi':s*R**3,'mean':q,'mean_drift':b,'G':G,'Q':Q,'Q_projected':Qp,'C_zero':C,'Jacob_sq':B,'D_Icap':Icap,'V_force_square':b2/D,
            'V_current_upper_point':W,'V_current_crude_lower_point':max(0.,lower),'slope_stationarity_defect':(qb-q*b)/D+1,
            'normalized_curvature_point':(2*D*C-b2)*s/D**2,'current_upper_over_s2_point':D*W/s}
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
        refs.append(moments(ref,R,keys,k2,tau,F));del ref
        x=np.load(f)['snapshots'];dat.append([moments(x[j],R,keys,k2,tau,F)for j in (0,1)]);del x
    ref=np.concatenate(refs);E=exact(R,keys,k2,tau,F)
    for j in (0,1):
        Y=np.concatenate([x[j]for x in dat]);stats={}
        for name,M in [('raw',Y),('cv',Y-ref+E)]:
            stats[name]={'pooled':summary(M,R,tau),'roots':[summary(M[i:i+4],R,tau)for i in (0,4)],'leave_one':[summary(np.delete(M,i,axis=0),R,tau)for i in range(8)]}
        rows.append({'R':R,'level':['coarse','fine'][j],'tau':tau,'F':F,'stats':stats})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'actual zero-mode directional Fisher upper conditional on true stationary law; finite-burn descriptive point estimates not certified bounds','rows':rows},indent=2))
