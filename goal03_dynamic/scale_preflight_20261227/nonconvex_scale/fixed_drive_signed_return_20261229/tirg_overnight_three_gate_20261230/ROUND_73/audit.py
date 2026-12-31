"""Reanalysis ONLY. No physical integrations, actual new experiments, R6/confirmation, or time-odd movies.
Original R4/R5 zero-field coarse split archive + deterministic original Gaussian reference convolution.
"""
from pathlib import Path
import sys,json,hashlib,itertools
import numpy as np
from scipy.optimize import brentq
from scipy.signal import lfilter
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path.cwd()
dirs={4:"first_gate_R4_static_preflight_raw_20261230",5:"first_gate_R5_matched_raw_20261230"}
def cross(*args):
    n=len(args[0]); k=len(args)
    return np.mean([np.prod([v[i] for v,i in zip(args,ix)]) for ix in itertools.permutations(range(n),k)])
def means(m,d,V,include_third=True):
    # independent chain products remove own-chain finite-window mean noise bias.
    r2=(d[1].mean()-2*cross(m[0],d[0]))*V
    r3=(d[2].mean()-3*cross(m[1],d[0])-3*cross(m[0],d[1])+6*cross(m[0],m[0],d[0]))*V**1.5 if include_third else None
    return [float(d[0].mean()),float(r2),float(r3) if r3 is not None else None]
def calc(q,b,y,c,R,m,H,lag):
    V=R**3; ar=np.exp(-m*H);mu=m/R**2;bet=(1-ar)/mu;var=1/(R*m);v=var*(1-ar**2)
    innovation=q[1:]-q[:-1]-bet*b[:-1]
    assert np.max(abs(innovation-(y[1:]-ar*y[:-1])))<1e-12
    score=bet*innovation/v
    n=len(q)-lag
    S=np.concatenate([np.zeros((1,q.shape[1])),np.cumsum(score,axis=0)],axis=0); s=S[lag:]-S[:-lag]
    x0=q[:n]-c;xT=q[lag:]-c;y0=y[:n];yT=y[lag:]
    ref=(1-ar**lag)/mu
    # actual E f(q_T) derivative from original exact discrete field score.
    # f(q_0) predictable, reference y^k expectations known, fixed CV coefficient 1.
    # FDT comparator is separately controlled, no equality assumed in active system.
    e=np.array([0.,var,0.])
    raw=np.array([np.mean((xT**k-x0**k)*s,0) for k in [1,2,3]])
    refD=np.array([ref,0.,3*var*ref])
    cv=np.array([np.mean(((xT**k-x0**k)-(yT**k-y0**k))*s,0)+refD[i] for i,k in enumerate([1,2,3])])
    fraw=np.array([V*np.mean(xT**k*(xT-x0),0) for k in [1,2,3]])
    fcv=np.array([V*np.mean(xT**k*(xT-x0)-yT**k*(yT-y0),0)+refD[i] for i,k in enumerate([1,2,3])])
    mt=np.array([np.mean(xT**k,0) for k in [1,2,3]])
    mcv=np.array([np.mean(xT**k-yT**k,0)+e[i] for i,k in enumerate([1,2,3])])
    # Comparator central cumulant derivatives use matching endpoint moments of the same finite-time target.
    result={}
    for name,mm,dd in [('raw',mt,raw),('cv',mcv,cv),('fdt_raw',mt,fraw),('fdt_cv',mcv,fcv)]:
        res=means(mm,dd,V)
        loo=[means(np.delete(mm,i,axis=1),np.delete(dd,i,axis=1),V) for i in range(4)]
        result[name]={'response_mean_chi_scaledk3':res,'leave_one':loo,'raw_moment_deriv_by_chain':dd.tolist(),'moments_by_chain':mm.tolist()}
    return {'T':lag*H*R**2,'ref_response':ref,'original_meanq':float(c+mcv[0].mean()),'estimators':result}
rows=[]
for R,dirname in dirs.items():
    p=base/dirname; rec=json.load(open(p/'RECEIPT.json'));d=np.load(p/'STATIC_DEVELOPMENT.npz')
    K=d['K'];N=len(K);i0=N//2;H=rec['step_coarse'];first=rec['first_coarse_retained_step']
    assert K[i0]==0 and first==1334
    # exact q-only normal draws from original acquired noise sequence; no added random run.
    rng=np.random.default_rng(rec['seed']); z=rng.standard_normal((8001,4,N))[:,:,i0]
    for j,tau in enumerate(d['taus']):
        r=R**2*tau;u=R/3;g=.02*(R/3)**-.5
        def b_at(m):
            v=np.sum(1/(m+K));src=g*np.sum(K/(m+K))
            return brentq(lambda b:r*b+u*(b**3+3*b*v)/6-src,0.,40.)
        m=brentq(lambda m:m-r-u*(b_at(m)**2+np.sum(1/(m+K)))/2,.001,100.)
        arhalf=np.exp(-m*H/2); sigma=np.sqrt(-np.expm1(-m*H)/m); init=z[0]/np.sqrt(m)
        innovation=sigma*(arhalf*z[1::2]+z[2::2])
        y=lfilter([1.],[1.,-arhalf**2],innovation,axis=0,zi=(arhalf**2*init)[None,:])[0][first-1:]/np.sqrt(R)
        q=d['physical_scalar'][:,0,j,:,0];b=d['physical_scalar'][:,0,j,:,9]
        assert len(y)==len(q)==int(d['stat_count'])
        c=b_at(m)/np.sqrt(R)
        results=[calc(q,b,y,c,R,m,H,round(T/(H*R**2))) for T in [1,2,4,8,16]]
        rows.append({'R':R,'tau':float(tau),'sha256':hashlib.sha256((p/'STATIC_DEVELOPMENT.npz').read_bytes()).hexdigest(),'anchor':float(c),'results':results})
print(json.dumps({'scope':'finite-burn coarse original zero-field static archive; no acquisition, no nonlinear integration. Field derivatives of finite-window mean, susceptibility V Var(q), and V^1.5 third cumulant. Cross-chain products and exact existing innovation controls; FDT comparison not assumed equal. Four independent chains, overlapping windows, leave-one descriptive only.','rows':rows},indent=2))
