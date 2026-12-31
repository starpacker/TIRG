"""R84 existing unordered static archives. Resolve R83 projected feedback by
cutoff in physical kappa and integer wave number. C triangle allocation uses
maximum leg shell, not an independent-votes statistic. Gaussian reference only."""
import numpy as np,json,hashlib,math,sys
from pathlib import Path
from scipy.fft import irfftn,next_fast_len
wd=Path(__file__).resolve().parent.parent
prev=wd/'tirg_r83_nongaussian'
code=(prev/'audit.py').read_text()
ns={'__file__':str(prev/'audit.py')}
exec(code[:code.index('\nrows=[]')],ns)
old=ns['old'];new=ns['new'];a=ns['a']
result=json.loads((prev/'RESULT.json').read_text())
def moments(z,R,keys,k2,cuts):
    n=len(keys);zi=n//2;P=next_fast_len(4*R+1)
    q=z[...,zi].real/np.sqrt(R);pow=abs(z)**2/R
    p=q[...,None]**np.arange(5)
    flat=z.reshape(-1,n)
    out=[]
    for cut in cuts:
        sel=(k2>0)&(k2<=cut);A=pow[...,sel].sum(-1);G=(pow[...,sel]*k2[sel]/R**2).sum(-1)
        pos=sel&(keys[:,2]>=0);co=tuple((keys[pos]%P)[:,i] for i in range(3))
        cs=[]
        if not np.any(sel): C=np.zeros(q.shape)
        else:
            for j in range(0,len(flat),24):
                f=flat[j:j+24];d=np.zeros((len(f),P,P,P//2+1),complex)
                d[:,co[0],co[1],co[2]]=f[:,pos]
                phi=irfftn(d,s=(P,)*3,axes=(-3,-2,-1))*P**3/np.sqrt(R)
                cs.extend(np.mean(phi**3,axis=(-3,-2,-1)))
            C=np.array(cs).reshape(q.shape)
        out.append(np.stack([np.mean(w[...,None]*p,axis=0) for w in (A,C,G)],axis=1))
    return np.stack(out,axis=1)
def exact(R,k2,cuts):
    m0=old['m0'];var=1/(R*m0);q=np.array([1,0,var,0,3*var**2]);s=1/(9*k2+m0)/R
    ans=[]
    for cut in cuts:
        sel=(k2>0)&(k2<=cut)
        ans.append(np.stack([q*s[sel].sum(),q*0,q*np.sum(s[sel]*k2[sel]/R**2)]))
    return np.array(ans)
def proj(M,p,R):
    mean=p['mean'];v=p['chi']/R**3;s=np.sqrt(v);c=p['c'];den=p['g_bare']*p['hvar']
    zz=np.array([np.pad([math.comb(k,i)*(-mean)**(k-i)/s**k for i in range(k+1)],(0,4-k)) for k in range(4)])
    h=zz[3]-np.array(c)@zz[:3];hq=np.r_[0,h[:-1]]
    m=M.mean(axis=0)
    Vs=R**3*s
    parts=np.stack([-Vs*(m[:,0]@hq)/6,-Vs*(m[:,1]@h)/18,Vs*a*(m[:,2]@h)],axis=1)/den
    return {'cumulative_parts':parts.tolist(),'cumulative_total':parts.sum(-1).tolist(),
           'band_parts':np.diff(parts,axis=0,prepend=np.zeros((1,3))).tolist(),
           'closure_total':float(parts[-1].sum()-p['screening_fraction_direct']),
           'closure_parts':(parts[-1]-np.array([p['components'][k] for k in ['qA','C','active_G']])/den).tolist()}
rows=[]
for R in [3,4,5,8]:
    keys=np.array([(i,j,k) for i in range(-R,R+1) for j in range(-R,R+1) for k in range(-R,R+1) if i*i+j*j+k*k<=R*R]);k2=np.sum(keys*keys,axis=1)
    cuts=sorted(set([1,4]+[int(np.floor((R*x)**2+1e-10)) for x in [.25,.5,.75,1.]]))
    counts=np.bincount(k2);m0=old['m0']
    comparator=[R/2*sum(counts[k]/(9*k+m0)**2 for k in range(1,n+1)) for n in cuts]
    data=[];refs=[]
    for seed in (old['seeds'][R] if R<8 else new['seeds'][R]):
        if R<8:
            f=wd/'tirg_r75_calibrated_static_raw'/f'R{R}_static_drift_20261227{seed}_snapshots.npz';sha=old['hashes'][seed];ref=old['gaussian_ref'](202612270000+seed,9*k2)
        else:
            f=wd/'tirg_r8_static_20261231/replacement_raw'/f'R8_{seed}_unordered_static.npz';sha=json.loads((f.parent/f'R8_{seed}_RECEIPT.json').read_text())['sha256'];ref=new['gaussian_ref'](seed,9*k2)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
        refs.append(moments(ref,R,keys,k2,cuts));del ref
        x=np.load(f)['snapshots'];data.append([moments(x[j],R,keys,k2,cuts) for j in (0,1)]);del x
    ref=np.concatenate(refs,axis=0);E=exact(R,k2,cuts)
    for j in (0,1):
        dat=np.concatenate([x[j] for x in data],axis=0);rr=next(x for x in result['rows'] if x['R']==R and x['level']==['coarse','fine'][j])
        stats={}
        for name,M in [('raw',dat),('cv',dat-ref+E)]:
            p=rr['stats'][name]
            stats[name]={'pooled':proj(M,p['pooled'],R),'roots':[proj(M[i:i+4],p['roots'][i//4],R) for i in (0,4)],'leave_one':[proj(np.delete(M,i,axis=0),p['leave_one'][i],R) for i in range(8)]}
            for v in [stats[name]['pooled']]+stats[name]['roots']+stats[name]['leave_one']:
                assert abs(v['closure_total'])<1e-9 and max(abs(x) for x in v['closure_parts'])<1e-9
        rows.append({'R':R,'level':['coarse','fine'][j],'cut_n2':cuts,'cut_kappa':[np.sqrt(v)/R for v in cuts],'stats':stats,'gaussian_cavity_comparator':comparator})
    print('done',R,file=sys.stderr,flush=True)
print(json.dumps({'scope':'R83 exact sum decomposition of existing finite burn static point estimators; not confidence interval or thermodynamic limit','rows':rows},indent=2))
