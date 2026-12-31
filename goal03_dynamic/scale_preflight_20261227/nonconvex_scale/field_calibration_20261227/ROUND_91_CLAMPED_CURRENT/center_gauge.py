"""Reference-centered trial Poisson gauge: u_c=u−u0(q). Exact population invariance.
This replays b_q only on same static archives, no new physics.
"""
import numpy as np, json,hashlib,sys
from pathlib import Path
from scipy.fft import irfftn,next_fast_len
from scipy.special import roots_hermitenorm
from numpy.polynomial import Polynomial
wd=Path(__file__).resolve().parent.parent
p=wd/'tirg_r83_nongaussian/audit.py';ns={'__file__':str(p)};exec(p.read_text().split('\nrows=[]')[0],ns)
old=ns['old'];new=ns['new'];a=ns['a'];m0=old['m0']
r83=json.loads((p.parent/'RESULT.json').read_text());orig=json.loads((wd/'tirg_r91_clamped_current/RESULT.json').read_text())
def vals(q,bq,R,k2):
    kk=k2[k2>(R/2)**2];v=1/(R*(9*kk+m0));D=1/R**3
    lam=9*kk[None,:]/R**2+m0/R**2+q[:,None]**2/6;lp=q[:,None]/3
    terms=[]
    for j in range(4):
        w=q[:,None]**(j+1);wp=(j+1)*q[:,None]**j
        wpp=np.zeros_like(w) if j==0 else (j+1)*j*q[:,None]**(j-1)
        du=-1.5*(wp/lam-w*lp/lam**2)@v
        ddu=-1.5*(wpp/lam-2*wp*lp/lam**2-w/(3*lam**2)+2*w*lp**2/lam**3)@v
        terms.append(bq*du+D*ddu)
    return np.stack(terms,axis=-1)
def gauge(z,R,keys,k2,tau,F):
    x=z/np.sqrt(R);n=len(keys);P=next_fast_len(4*R+1);zi=n//2
    pos=keys[:,2]>=0;co=tuple((keys[pos]%P)[:,i] for i in range(3));fl=x.reshape(-1,n);out=[]
    for j in range(0,len(fl),32):
        f=fl[j:j+32];q=f[:,zi].real
        d=np.zeros((len(f),P,P,P//2+1),complex);d[:,co[0],co[1],co[2]]=f[:,pos]
        phi=irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3
        C3=np.mean(phi**3,axis=(-1,-2,-3));G=(abs(f)**2*k2/R**2).sum(-1)
        bq=F-tau*q-C3/18+a*G;out.extend(vals(q,bq,R,k2))
    return np.array(out).reshape(*x.shape[:-1],4).mean(0)
def exact(R,k2,tau,F,ng=96):
    v=1/(R*(9*k2+m0));A=v[k2>0].sum();G=(v*k2/R**2).sum()
    x,w=roots_hermitenorm(ng);q=x/np.sqrt(R*m0);bq=F-tau*q-q**3/18-q*A/6+a*G
    return (w/np.sqrt(2*np.pi))@vals(q,bq,R,k2)
def update(M,p,o,R):
    mu=p['mean'];s=np.sqrt(p['chi']/R**3);c=p['c'];z=Polynomial([-mu/s,1/s]);h=z**3-c[2]*z*z-c[1]*z-c[0]
    j0=M.mean(0)@h.coef/(s**3*p['hvar']);v=dict(o)
    v['T_q_current_generator_uncentered']=v['T_q_current_generator'];v['gauge_zero_exact']=j0
    v['T_q_current_generator_centered']=v['T_q_current_generator']-j0
    v['T_sum_centered']=v['T_cavity']+v['T_interaction_residual']+v['T_q_current_generator_centered']
    v['stationarity_closure_centered']=v['T_direct']-v['T_sum_centered'];return v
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
        refs.append(gauge(ref,R,keys,k2,tau,F));del ref
        x=np.load(f)['snapshots'];dat.append([gauge(x[j],R,keys,k2,tau,F) for j in (0,1)]);del x
    ref=np.concatenate(refs);ee=exact(R,k2,tau,F);check=exact(R,k2,tau,F,128);assert np.max(abs(ee-check))<1e-10
    for j in (0,1):
        Y=np.concatenate([x[j]for x in dat]);lev=['coarse','fine'][j]
        p=next(r for r in r83['rows']if r['R']==R and r['level']==lev)
        o=next(r for r in orig['rows']if r['R']==R and r['level']==lev);ss={}
        for name,M in [('raw',Y),('cv',Y-ref+ee)]:
            s=p['stats'][name];t=o['stats'][name]
            ss[name]={'pooled':update(M,s['pooled'],t['pooled'],R),'roots':[update(M[i:i+4],s['roots'][i//4],t['roots'][i//4],R) for i in (0,4)],'leave_one':[update(np.delete(M,i,axis=0),s['leave_one'][i],t['leave_one'][i],R)for i in range(8)]}
        rows.append({'R':R,'level':lev,'stats':ss})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'reference-centered gauge, exact zero in stationary marginal, raw and CV finite-burn estimates retained','rows':rows},indent=2))
