"""Original zero external field, pre-existing static scalar archives only.
Frozen compact cubic witness psi=(1-z²/9)^4_+, R95 math applied separately to original R4/R5.
Auxiliary exact same-innovation Gaussian convolution as R56/R58; no physical integration,
no movie or actual chronology used in test. Cref is static Gaussian cubic with exact zero mean.
"""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.optimize import brentq
from scipy.signal import lfilter
from scipy.fft import irfftn,next_fast_len
from scipy.special import roots_legendre
from numpy.polynomial import Polynomial
wd=Path(__file__).resolve().parent.parent
a=.18*np.sqrt(3);psi=Polynomial([1,0,-1/9])**4
old=json.loads((wd/'tirg_overnight_round58_feedback/RESULT.json').read_text())
def reference(R,d,receipt,rr,j):
    K=d['K'];N=len(K);i0=N//2;H=receipt['step_coarse'];first=receipt['first_coarse_retained_step']
    r=R**2*d['taus'][j];u=R/3;g=.02*(R/3)**-.5
    def b_at(m):
        v=np.sum(1/(m+K));src=g*np.sum(K/(m+K))
        return brentq(lambda b:r*b+u*(b**3+3*b*v)/6-src,0.,40.)
    m=brentq(lambda m:m-r-u*(b_at(m)**2+np.sum(1/(m+K)))/2,.001,100.)
    lam=m+K;af=np.exp(-lam*H/2);cf=np.sqrt(-np.expm1(-lam*H)/lam)
    Y=np.empty((4000,4,N),complex)
    for k in range(N):
        init=rr[0,:,k]/np.sqrt(lam[k]);innov=cf[k]*(af[k]*rr[1::2,:,k]+rr[2::2,:,k])
        Y[:,:,k]=lfilter([1.], [1.,-af[k]**2],innov,axis=0,zi=(af[k]**2*init)[None,:])[0]
    Y=Y[first-1:];assert len(Y)==int(d['stat_count'])
    q=(Y[...,i0].real+b_at(m))/np.sqrt(R);mu=b_at(m)/np.sqrt(R);var=1/(R*m)
    non=K>0;A=np.sum(abs(Y[...,non])**2,axis=-1)/R;G=np.sum(abs(Y[...,non])**2*K[non]/(9*R**2),axis=-1)/R
    EA=float(np.sum(1/lam[non])/R);EG=float(np.sum(K[non]/lam[non]/(9*R**2))/R)
    keys=d['keys'];P=next_fast_len(4*R+1);pos=keys[:,2]>=0;co=tuple((keys[pos]%P)[:,i]for i in range(3))
    x=(Y/np.sqrt(R)).reshape(-1,N);x[:,i0]=0;cl=[]
    for start in range(0,len(x),32):
        f=x[start:start+32];sp=np.zeros((len(f),P,P,P//2+1),complex);sp[:,co[0],co[1],co[2]]=f[:,pos]
        phi=irfftn(sp,s=(P,)*3,axes=(-3,-2,-1))*P**3
        cl.extend(np.mean(phi**3,axis=(-3,-2,-1)))
    C=np.array(cl).reshape(q.shape)
    return np.stack([q,A,G,C],axis=-1),mu,var,EA,EG
def summary(Y,Z,mu0,v0,EA,EG,R,tau,cv,compact=True,ng=180):
    q=Y[...,0];qg=Z[...,0];mu=q.mean();var=np.mean(q*q)-mu**2
    if cv:
        mu=q.mean()-qg.mean()+mu0;var=np.mean(q*q)-np.mean(qg*qg)+mu0**2+v0-mu**2
    if var<=0:raise ValueError('nonpositive variance')
    s=np.sqrt(var);z=(q-mu)/s;zg=(qg-mu)/s
    if compact:
        nodes,w=roots_legendre(ng);zz=3*nodes;q0=mu+s*zz;wg=3*w*s/np.sqrt(2*np.pi*v0)*np.exp(-.5*(q0-mu0)**2/v0)
        def f(z): return np.where(abs(z)<3,psi(z),0.)
    else:
        from scipy.special import roots_hermitenorm
        nodes,w=roots_hermitenorm(ng);q0=mu0+np.sqrt(v0)*nodes;zz=(q0-mu)/s;wg=w/np.sqrt(2*np.pi)
        def f(z):return np.ones_like(z)
    def mm(z):return np.array([np.mean(f(z)*z**k)for k in range(7)])
    M=mm(z)
    if cv:M=M-mm(zg)+np.array([np.sum(wg*f(zz)*zz**k)for k in range(7)])
    gram=np.array([[M[i+j]for j in range(3)]for i in range(3)]);eig=np.linalg.eigvalsh(gram);c=np.linalg.solve(gram,M[3:6]);H=M[6]-M[3:6]@c;hp=Polynomial([-c[0],-c[1],-c[2],1]);ph=psi*hp if compact else hp
    if H<=0 or eig[0]<=0:return {'invalid':'nonpositive pseudo moment Gram or cubic norm','H':float(H),'Gram_eigenvalues':eig.tolist(),'q_mean':mu,'s':s,'T':None,'target':None,'closure':None}
    def pieces(Y,z):
        q,A,G,C=np.moveaxis(Y,-1,0);h=ph(z);der=ph.deriv()(z)
        if compact:h=np.where(abs(z)<3,h,0.);der=np.where(abs(z)<3,der,0.)
        return np.stack([3*q*A*h,C*h,-18*a*G*h,der],axis=-1)
    test=pieces(Y,z).mean(axis=(0,1))
    if cv:
        Y0=np.stack([q0,np.full_like(q0,EA),np.full_like(q0,EG),np.zeros_like(q0)],axis=-1)
        test-=pieces(Z,zg).mean(axis=(0,1))-wg@pieces(Y0,zz)
    den=s**3*H;parts=-test[:3]/den;T=parts.sum();g=R**3*s**4/18;target=1-test[3]/(g*H)
    return {'q_mean':mu,'s':s,'chi_plugin':var*R**3,'H':H,'g_bare':g,'parts':parts.tolist(),'T':T,'target':target,'closure':T-target,'positive_kernel_third_response':-6*T,'Gram_condition':np.linalg.cond(gram)}
rows=[]
for R,dirname in [(4,'first_gate_R4_static_preflight_raw_20261230'),(5,'first_gate_R5_matched_raw_20261230')]:
    p=wd/dirname;receipt=json.loads((p/'RECEIPT.json').read_text());f=p/'STATIC_DEVELOPMENT.npz';sha=hashlib.sha256(f.read_bytes()).hexdigest();assert any(x['R']==R and x['sha256']==sha for x in old['rows'])
    d=np.load(f);N=len(d['K']);i0=N//2;rng=np.random.default_rng(receipt['seed']);rr0=rng.standard_normal((8001,4,N));rr=np.empty(rr0.shape,complex);rr[:,:,i0]=rr0[:,:,i0];rr[:,:,i0+1:]=(rr0[:,:,i0+1:]+1j*rr0[:,:,:i0][:,:,::-1])/np.sqrt(2);rr[:,:,:i0]=rr[:,:,i0+1:][:,:,::-1].conj();del rr0
    for j,tau in enumerate(d['taus']):
        Z,mu0,v0,EA,EG=reference(R,d,receipt,rr,j)
        for rate in (0,1):
            arr=d['physical_scalar'][:,rate,j];Y=arr[...,:4];q,A,G,C=np.moveaxis(Y,-1,0)
            assert np.max(abs((-tau*q-q**3/18-(3*q*A+C-18*a*G)/18)-arr[...,9]))<1e-10
            stats={}
            for compact in (True,False):
                for name in ('raw','cv'):
                    cv=name=='cv';res=summary(Y,Z,mu0,v0,EA,EG,R,tau,cv,compact)
                    if cv:
                        ck=summary(Y,Z,mu0,v0,EA,EG,R,tau,cv,compact,ng=220);assert (ck['T'] is None and res['T'] is None) or (abs(ck['T']-res['T'])<1e-7 and abs(ck['target']-res['target'])<1e-7)
                    loo=[summary(np.delete(Y,i,axis=1),np.delete(Z,i,axis=1),mu0,v0,EA,EG,R,tau,cv,compact)for i in range(4)]
                    stats[('compact_' if compact else 'full_')+name]={'pooled':res,'leave_one':loo}
            rows.append({'R':R,'tau':float(tau),'level':['coarse','fine'][rate],'source_sha256':sha,'stats':stats})
        print('done',R,tau,file=__import__('sys').stderr,flush=True)
print(json.dumps({'scope':'original zero-field only, existing scalar static records plus same-innovation analytic Gaussian reference; fixed compact/full witness, finite-burn point estimates; no time-order statistic or new trajectory','rows':rows},indent=2))
