"""Exact stationary mode-power drift identity, true unordered static fields.
No physical integration. Only existing archived Gaussian common-noise reference."""
import json,math,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.fft import irfftn,rfftn,next_fast_len
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';code=p.read_text();ns={'__file__':str(p)}
exec(code[:code.index('\nrows=[]')],ns)
old=ns['old'];new=ns['new'];a=ns['a']
def moments(z,R,keys,k2):
    # physical coefficients, normalized spatial average; D multiplier = i n/R
    x=z/np.sqrt(R);n=len(keys);zi=n//2;P=next_fast_len(4*R+1)
    pos=keys[:,2]>=0;neg=np.flatnonzero(~pos);co=tuple((keys[pos]%P)[:,i] for i in range(3))
    flat=x.reshape(-1,n);cubic=[];active=[]
    def field(f):
        d=np.zeros((len(f),P,P,P//2+1),complex);d[:,co[0],co[1],co[2]]=f[:,pos]
        return irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3
    def read(y):
        aa=rfftn(y,axes=(-3,-2,-1))/P**3
        d=np.empty((len(y),n),complex);d[:,pos]=aa[:,co[0],co[1],co[2]];d[:,neg]=d[:,n-1-neg].conj()
        return d
    for j in range(0,len(flat),16):
        f=flat[j:j+16];phi=field(f);cub=read(phi**3);G=np.zeros_like(phi)
        for k in range(3):
            g=field(f*(1j*keys[:,k]/R));G+=g*g
        dr=read(G)
        cubic.extend((f.conj()*cub).real);active.extend((f.conj()*dr).real)
    c=np.array(cubic).reshape(x.shape);g=np.array(active).reshape(x.shape);power=abs(x)**2
    # per chain & per mode; no chronology estimates.
    return np.stack([power.mean(0),c.mean(0),g.mean(0)],axis=1)
def exact(R,k2):
    v=1/(R*(9*k2+old['m0']));return np.stack([v,3*v.sum()*v,v*0])
def summary(M,R,k2,r):
    P,C,G=M.mean(0);tau=r/R**2;kal=np.sqrt(k2)/R;V=R**3
    H=P.sum()/6;data=[]
    for n2 in sorted(set(k2[k2>0])):
        ix=k2==n2;p=P[ix].mean();c=C[ix].mean();g=G[ix].mean()
        rawc=c/(18*p);rawg=-a*g/p
        sc=rawc-H;direct=sc+rawg;shape=1/(V*p)-9*n2/R**2-tau-H
        data.append({'n2':int(n2),'kappa':np.sqrt(n2)/R,'count':int(ix.sum()),'P':V*p,
            'Hartree':H,'sigma_cubic_connected':sc,'sigma_active':rawg,'sigma_direct':direct,'sigma_shape':shape,
            'residual':direct-shape})
    # shell bands, with equal shell weight; not independent statistics.
    bands=[]
    for lo,hi in ((0,.25),(.25,.5),(.5,.75),(.75,1.0000001)):
        a0=[x for x in data if lo<x['kappa']<=hi]
        if a0:
            bands.append({'lo':lo,'hi':hi,'n_shells':len(a0),**{k:float(np.mean([x[k] for x in a0])) for k in ('sigma_cubic_connected','sigma_active','sigma_direct','sigma_shape','residual')}})
    return {'Hartree':H,'tau_plus_Hartree':tau+H,'shells':data,'bands':bands}
rows=[]
for R in (3,4,5,8):
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    data=[];refs=[]
    for seed in (old['seeds'][R] if R<8 else new['seeds'][R]):
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(moments(ref,R,keys,k2));del ref
        x=np.load(f)['snapshots'];data.append([moments(x[j],R,keys,k2) for j in (0,1)]);del x
    ref=np.concatenate(refs);E=exact(R,k2);r=(old if R<8 else new)['params'][R][0]
    for j in (0,1):
        Y=np.concatenate([x[j] for x in data]);stats={}
        for name,M in [('raw',Y),('cv',Y-ref+E)]:
            # Preserve all pooled/rootwise shell data; leave-one only bands and first shell for compactness.
            p=summary(M,R,k2,r);roots=[summary(M[i:i+4],R,k2,r) for i in (0,4)]
            loo=[summary(np.delete(M,i,axis=0),R,k2,r) for i in range(8)]
            for row in loo:row['first_shell']=row.pop('shells')[0]
            stats[name]={'pooled':p,'roots':roots,'leave_one':loo}
        rows.append({'R':R,'level':['coarse','fine'][j],'stats':stats})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'finite-burn unordered static archives, exact stationary identity at population, descriptive sample estimates only','rows':rows},indent=2))
