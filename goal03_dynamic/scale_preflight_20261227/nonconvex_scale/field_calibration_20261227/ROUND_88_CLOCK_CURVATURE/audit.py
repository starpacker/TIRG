"""R88 short-time correlation curvature from static actual force moments; no movie,
no chronology reconstruction, no physical integration. Gaussian reference analytic Wick."""
import math,json,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.fft import irfftn,rfftn,next_fast_len,fftn,ifftn
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';ns={'__file__':str(p)}
exec(p.read_text().split('\nrows=[]')[0],ns)
old=ns['old'];new=ns['new'];a=ns['a']
def moments(z,R,keys,k2,tau):
    x=z/np.sqrt(R);n=len(keys);P=next_fast_len(4*R+1)
    pos=keys[:,2]>=0;neg=np.flatnonzero(~pos);co=tuple((keys[pos]%P)[:,i] for i in range(3))
    flat=x.reshape(-1,n);out=[]
    def field(f):
        d=np.zeros((len(f),P,P,P//2+1),complex);d[:,co[0],co[1],co[2]]=f[:,pos]
        return irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3
    def read(y):
        aa=rfftn(y,axes=(-3,-2,-1))/P**3;d=np.empty((len(y),n),complex);d[:,pos]=aa[:,co[0],co[1],co[2]];d[:,neg]=d[:,n-1-neg].conj()
        return d
    L=9*k2/R**2+tau
    for j in range(0,len(flat),16):
        f=flat[j:j+16];phi=field(f);cub=read(phi**3);G=np.zeros_like(phi)
        for k in range(3):
            g=field(f*(1j*keys[:,k]/R));G+=g*g
        dr=read(G);b=-f*L-cub/18+a*dr
        out.extend(np.stack([abs(f)**2,(f.conj()*b).real,abs(b)**2],axis=1))
    v=np.array(out).reshape(*x.shape[:-1],3,n)
    return v.mean(0)
def exact(R,keys,k2,tau):
    v=1/(R*(9*k2+old['m0']));H=v.sum()/6;L=9*k2/R**2+tau
    N=len(keys);P=next_fast_len(4*R+1);co=tuple((keys%P)[:,i] for i in range(3))
    def fft(x):
        d=np.zeros((P,)*3);d[co]=x
        return fftn(d)
    def convolve(x,n):
        return ifftn(fft(x)**n).real[co]
    cubic=6*convolve(v,3)
    active=np.zeros(N)
    for i in range(3):
        for j in range(3):
            active+=2*convolve(v*keys[:,i]*keys[:,j]/R**2,2)
    # Wick: b=-(L+H)X - :X^3:/18 + a|DX|². Cross terms vanish for nonzero k.
    return np.stack([v,-(L+H)*v,(L+H)**2*v+cubic/18**2+a*a*active])
def summary(M,R,k2,tau):
    Q,B,U=M.mean(0);D=1/R**3;H=Q.sum()/6;out=[]
    for n2 in sorted(set(k2[k2>0])):
        ix=k2==n2;v=Q[ix].mean();b=B[ix].mean();u=U[ix].mean()
        lam=D/v;lh=9*n2/R**2+tau+H
        C2=2*D*lh-u
        diff=u+2*lam*b+lam*lam*v
        out.append({'n2':int(n2),'kappa':np.sqrt(n2)/R,'P':v/D,'tau_initial':1/lam,
          'slope_stationarity_defect':b/D+1,'force_variance':u,'C2_model_stationarity':C2,
          'normalized_curvature':C2*v/D**2,'curvature_minus_OU':C2*v/D**2-1,
          'orthogonal_residual_force_ratio':diff/(D*lam),
          'hartree_lambda_ratio':lh/lam,'identity_residual':C2*v/D**2-(2*lh/lam-1-diff/(D*lam)),
          'approximation_caveat':'stationary identity applied to finite-burn static point estimates'})
    return {'Hartree':H,'shells':out}
rows=[]
for R in (3,4,5,8):
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    params=(old if R<8 else new)['params'][R];tau=params[0]/R**2
    data=[];refs=[]
    for seed in (old['seeds'][R] if R<8 else new['seeds'][R]):
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(moments(ref,R,keys,k2,tau));del ref
        x=np.load(f)['snapshots'];data.append([moments(x[j],R,keys,k2,tau) for j in (0,1)]);del x
    ref=np.concatenate(refs);E=exact(R,keys,k2,tau)
    for j in (0,1):
        Y=np.concatenate([x[j] for x in data]);stats={}
        for name,M in [('raw',Y),('cv',Y-ref+E)]:
            p=summary(M,R,k2,tau);roots=[summary(M[i:i+4],R,k2,tau) for i in (0,4)]
            loo=[summary(np.delete(M,i,axis=0),R,k2,tau) for i in range(8)]
            for row in roots+loo:row['first_shell']=row.pop('shells')[0]
            stats[name]={'pooled':p,'roots':roots,'leave_one':loo}
        rows.append({'R':R,'level':['coarse','fine'][j],'stats':stats})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'static point estimates of stationary right-sided correlation derivative identity; no time order; actual stationary and asymptotic clock not established','rows':rows},indent=2))
