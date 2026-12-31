"""No new physical integration: frozen unordered R3/4/5/8 archives.
Reuses the original exact Gaussian common-noise reference only.
Zero-mode stationary polynomial marginal score projection, up to degree six."""
import numpy as np, json, hashlib, math, sys
from pathlib import Path
from scipy.fft import irfftn,next_fast_len
wd=Path(__file__).resolve().parent.parent
def load_ref(p):
    s=p.read_text()
    # The original code's final loop is not executed.
    env={'__name__':'ref'}
    exec(s[:s.index('rows=[]')],env)
    return env
old=load_ref(wd/'tirg_r78_full_control/audit.py')
new=load_ref(wd/'tirg_r8_static_20261231/r8_static_analysis.py')
a=.18*np.sqrt(3)
def moments(z,R,keys,k2):
    n=len(keys);zi=n//2;P=next_fast_len(4*R+1)
    q=z[...,zi].real/np.sqrt(R)
    pow=abs(z)**2/R
    A=pow[...,k2>0].sum(-1);G=(pow*k2/R**2).sum(-1)
    pos=keys[:,2]>=0;co=tuple((keys[pos]%P)[:,i] for i in range(3))
    flat=z.reshape(-1,n);cs=[]
    for j in range(0,len(flat),16):
        f=flat[j:j+16].copy();f[:,zi]=0
        r=np.zeros((len(f),P,P,P//2+1),complex)
        r[:,co[0],co[1],co[2]]=f[:,pos]
        phi=irfftn(r,s=(P,)*3,axes=(-3,-2,-1))*P**3/np.sqrt(R)
        cs.extend(np.mean(phi**3,axis=(-3,-2,-1)))
    C=np.array(cs).reshape(q.shape)
    # E[q^k], E[q^k A], E[q^k C], E[q^k G]; all chainwise.
    return np.stack([np.mean(q[...,None]**np.arange(7),axis=0),
        np.mean(A[...,None]*q[...,None]**np.arange(7),axis=0),
        np.mean(C[...,None]*q[...,None]**np.arange(7),axis=0),
        np.mean(G[...,None]*q[...,None]**np.arange(7),axis=0)],axis=1)
def exact(R,k2):
    m0=old['m0'];s=1/(9*k2+m0)/R
    v=1/(R*m0)
    q=np.array([1,0,v,0,3*v*v,0,15*v**3])
    return np.stack([q,q*s[k2>0].sum(),q*0,q*np.sum(s*k2/R**2)],axis=0)
def summary(M,R,r,H):
    # Plug-in normalized Gram, not unbiased central moments. Rootwise and omit-one sensitivity explicit.
    Q,A,C,G=M.mean(0)
    mu=Q[1];v=Q[2]-mu**2;s=np.sqrt(v)
    def zpoly(k):
        x=np.zeros(7)
        for i in range(k+1): x[i]=math.comb(k,i)*(-mu)**(k-i)/s**k
        return x
    Z=np.stack([zpoly(k) for k in range(7)],axis=0)
    m=Z@Q
    gram=np.array([[m[i+j] for j in range(3)] for i in range(3)])
    rhs=m[3:6];c=np.linalg.solve(gram,rhs)
    h=Z[3]-c@Z[:3]
    hvar=m[6]-rhs@c
    if hvar<=0: raise ValueError('nonpositive cubic Gram')
    # h is orthogonal to constant, q and q^2. E[h b] = D/s (c_1-3) at stationarity.
    g=R**3*v*v/18
    factor=R**3*s
    # shift q*h in polynomial basis
    hq=np.r_[0.,h[:-1]]
    hq3=np.r_[np.zeros(3),h[:-3]]
    contributions={'bare_q3':-factor*(hq3@Q)/18,'qA':-factor*(hq@A)/6,'C':-factor*(h@C)/18,'active_G':factor*a*(h@G)}
    Hproj=contributions['qA']+contributions['C']+contributions['active_G']
    theo=c[1]-3
    full=sum(contributions.values())
    # h observable score and Rayleigh projection of conditional nonlinear drift.
    stat_g=-theo/hvar
    direct_g=-full/hvar
    # Check first/second marginal stationarity as well.
    F=H/R**2.5;tau=r/R**2
    B=F*Q[:4]-tau*Q[1:5]-Q[3:7]/18-A[1:5]/6-C[:4]/18+a*G[:4]
    # E[b], and normalized E[Z b], E[Z^2 b], E[Z^3 b]
    bb=factor*(Z[:4,:4]@B)
    return {'mean':mu,'chi':R**3*v,'m':m.tolist(),'Binder':1-m[4]/3,
        'gram_condition':float(np.linalg.cond(gram)),'hvar':hvar,'c':c.tolist(),
        'g_bare':g,'g_stationary_shape':stat_g,'g_direct_drift':direct_g,
        'ratio_shape_to_bare':stat_g/g,'ratio_drift_to_bare':direct_g/g,
        'screening_fraction_direct':Hproj/(g*hvar),'components':contributions,
        'stationary_rhs':theo,'full_drift':full,'normalized_residual':full-theo,
        'lower_Fisher_excess_if_stationary':theo**2/hvar,
        'other_normalized_stationarity_residuals':(bb+np.r_[0.,1.,0.,3.]).tolist(),
        'algebra_bare_error':contributions['bare_q3']+g*hvar}
rows=[]
for R in [3,4,5,8]:
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    data=[];refs=[];receipts=[]
    for seed in (old['seeds'][R] if R<8 else new['seeds'][R]):
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz'
            sha=old['hashes'][seed];rseed=202612270000+seed
            ref=old['gaussian_ref'](rseed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz'
            sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];rseed=seed
            ref=new['gaussian_ref'](rseed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(moments(ref,R,keys,k2));del ref
        x=np.load(f)['snapshots'];data.append([moments(x[j],R,keys,k2) for j in range(2)]);del x
        receipts.append({'seed':rseed,'sha256':sha,'file':f.name})
    reference=np.concatenate(refs,axis=0);E=exact(R,k2)
    for j in range(2):
        raw=np.concatenate([x[j] for x in data],axis=0);cv=raw-reference+E
        stats={}
        for name,M in [('raw',raw),('cv',cv)]:
            params=(old if R<8 else new)['params'][R]
            stats[name]={'pooled':summary(M,R,*params),
                'roots':[summary(M[i:i+4],R,*params) for i in [0,4]],
                'leave_one':[summary(np.delete(M,i,axis=0),R,*params) for i in range(8)]}
        rows.append({'R':R,'level':['coarse','fine'][j],'receipts':receipts,'stats':stats})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'existing unordered static data only; exact marginal identity applies to true invariant distribution, empirical finite-burn plug-in is descriptive','rows':rows},indent=2))
