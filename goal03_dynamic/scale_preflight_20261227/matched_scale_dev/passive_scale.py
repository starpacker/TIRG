"""Development-only geometrically matched fixed physical UV passive calibration.
Scaling is for normalized spatial Fourier field with physical volume noise D proportional L^-3.
Not an active stationary correlation length or physical KL.
"""
from fractions import Fraction
import numpy as np,json,time
from pathlib import Path
from scipy.fft import irfftn
from scipy.optimize import brentq
here=Path(__file__).resolve().parent
def modes(R):
    keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R],int)
    K=9*np.sum(keys*keys,axis=1);assert np.all(keys+keys[::-1]==0)
    return keys,K
def realnoise(rng,b,N):
    r=rng.standard_normal((b,N));z=np.empty_like(r,dtype=complex);n=N//2
    z[:,n]=r[:,n];z[:,n+1:]=(r[:,n+1:]+1j*r[:,n-1::-1])/np.sqrt(2)
    z[:,:n]=z[:,n+1:][:,::-1].conj();return z
def field(Y,keys,P):
    p=np.flatnonzero(keys[:,2]>=0);coords=tuple((keys[p]%P)[:,i]for i in range(3))
    a=np.zeros((len(Y),P,P,P//2+1),complex);a[:,coords[0],coords[1],coords[2]]=Y[:,p]
    return irfftn(a,s=(P,P,P),axes=(-3,-2,-1))*P**3
def root_mass(K,u,r):
    return brentq(lambda m:m-r-u/2*np.sum(1/(m+K)),.001,100)
def data(seed,R,proposal,n=4096):
    keys,K=modes(R);N=len(K);rng=np.random.default_rng(seed)
    P=1
    while P<=4*R:P*=2
    records=[]
    for j in range(0,n,32):
        B=min(32,n-j);Y=realnoise(rng,B,N)/np.sqrt(K+proposal)
        Z=field(Y,keys,P);V=np.mean(Z**4,axis=(-3,-2,-1))
        norm=np.sum(abs(Y)**2,axis=1);p0=abs(Y[:,N//2])**2
        sh=[np.mean(abs(Y[:,K==k])**2,axis=1) for k in (9,18,36,45)if np.any(K==k)]
        records.append(np.column_stack([norm,V,p0,*sh]))
    return np.concatenate(records),N,P
def estimate(dat,prop,u,r):
    lw=(prop-r)*dat[:,0]/2-u*dat[:,1]/24;lw-=lw.max();w=np.exp(lw);s=w.sum();a=dat[:,2:].T@w/s
    ess=s*s/(w@w);ratio=a[0]/a[1]
    # iid importance ratio delta-method SE (diagnostic)
    z=w/s*(dat[:,2]-ratio*dat[:,3])/a[1];se=np.sqrt(np.sum(z*z))
    # optimal transport to correlation length convention.
    return dict(r=float(r),S0=float(a[0]),S1=float(a[1]),S2=float(a[2]),ratio=float(ratio),ratio_SE=float(se),xi_over_L=float(np.sqrt(max(0,ratio-1))/(2*np.pi)),ESS=float(ess))
def main():
    start=time.time();k0=modes(3)[1];m0=root_mass(k0,1,1)
    out=[];base=[]
    for R in (3,4,5,6):
        kap=R/3;u=kap;keys,K=modes(R);rH=m0-u/2*np.sum(1/(m0+K))
        # two independent weighted panels and common mass reweighting.
        rows=[]
        for seed in (202612270540+R,202612270550+R):
            dat,N,P=data(seed,R,m0,3072)
            if R==3:target=estimate(dat,m0,u,1)['ratio'];base.append(target)
            else:target=base[len(rows)]
            # solve only within prespecified broad development calibration interval.
            grid=np.linspace(rH-2.0,rH+2.0,17)
            if R==3:root=1.
            else:
                ff=lambda r:estimate(dat,m0,u,r)['ratio']-target
                if ff(grid[0])*ff(grid[-1])<0:root=brentq(ff,grid[0],grid[-1])
                else:root=float(grid[np.argmin([abs(ff(x))for x in grid])])
            rr=estimate(dat,m0,u,root);rr.update(seed=seed,independent_target_ratio=target,root_bracket=[float(grid[0]),float(grid[-1])],bare_r=rr['r']/kap**2,active_g_canonical=.02*kap**-.5,nonnegative_bare_mass=rr['r']>=0)
            gridrows=[estimate(dat,m0,u,x)for x in [0,1,*grid]]
            np.savez_compressed(here/f'passive_{R}_{seed}.npz',records=dat)
            rows.append(dict(matched=rr,grid=gridrows));print(R,seed,rr,'seconds',time.time()-start,flush=True)
        out.append(dict(R=R,kappa=kap,modes=N,grid=P,proposal_mass=m0,Hartree_guess_rprime=rH,rows=rows))
        (here/'passive_scale.json').write_text(json.dumps(dict(scope='development passive static calibration under declared physical-volume rescaling, fixed physical cutoff; NOT original active xi or Gate D',base_target=base,scales=out),indent=2)+'\n')
if __name__=='__main__':main()
