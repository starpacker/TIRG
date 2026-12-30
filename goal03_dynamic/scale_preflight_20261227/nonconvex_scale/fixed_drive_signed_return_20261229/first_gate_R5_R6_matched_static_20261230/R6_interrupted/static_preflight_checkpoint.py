"""Matched original zero-field R5/R6 static DEVELOPMENT only.
Two frozen masses, four independent starts, coarse/fine paired physical dt=.048/.024.
Exactly 96000 step updates per size, aggregate cap 192000; no rerun or direction test.
Execute replacement R6 only after a new explicit owner authorization. Numerical path unchanged; atomic persistent checkpoint after every 250 coarse steps.
"""
import os, json, argparse, time
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.fft import rfftn, irfftn, next_fast_len
from scipy.optimize import brentq
TAUS=np.array([-.234,-.15625]); CHAINS=4; COARSE=4000; FIRST=1334; LIMIT=96000
R=None; V=None; RS=None; H=None; SEED=None

def configure(size):
    global R,V,RS,H,SEED
    assert size in (5,6)
    R=size; V=R**3; RS=R*R*TAUS; H=.048/(R*R); SEED=202612300451+size*100
class Model:
    def __init__(self):
        self.keys=np.array([(i,j,k)for i in range(-R,R+1)for j in range(-R,R+1)for k in range(-R,R+1)if i*i+j*j+k*k<=R*R],int)
        self.K=9*np.sum(self.keys**2,axis=1); self.N=len(self.K); self.i0=self.N//2
        assert np.all(self.keys+self.keys[::-1]==0)
        self.P=next_fast_len(4*R+1);self.pos=np.flatnonzero(self.keys[:,2]>=0);self.neg=np.flatnonzero(self.keys[:,2]<0)
        self.coord=tuple((self.keys[self.pos]%self.P)[:,d] for d in range(3))
        self.u=R/3;self.g=.02*(R/3)**-.5;self.a=.18*np.sqrt(3); self.c=self.a/9
        ms=[];bs=[]
        for r in RS:
            def b_at(m):
                v=np.sum(1/(m+self.K));src=self.g*np.sum(self.K/(m+self.K))
                return brentq(lambda b:r*b+self.u*(b**3+3*b*v)/6-src,0.,40.)
            m=brentq(lambda m:m-r-self.u*(b_at(m)**2+np.sum(1/(m+self.K)))/2,.001,100.)
            ms.append(m);bs.append(b_at(m))
        self.m=np.array(ms);self.b=np.array(bs);self.linear=self.K[None,None,:]+self.m[:,None,None]
        self.low=np.flatnonzero(self.K<=81)
    def field(self,Y):
        a=np.zeros((*Y.shape[:-1],self.P,self.P,self.P//2+1),complex)
        a[...,self.coord[0],self.coord[1],self.coord[2]]=Y[...,self.pos]
        return irfftn(a,s=(self.P,)*3,axes=(-3,-2,-1))*self.P**3
    def modes(self,x):
        a=rfftn(x,axes=(-3,-2,-1))/self.P**3
        y=np.empty((*x.shape[:-3],self.N),complex);y[...,self.pos]=a[...,self.coord[0],self.coord[1],self.coord[2]];y[...,self.neg]=y[...,self.N-1-self.neg].conj();return y
    def noise(self,rng):
        r=rng.standard_normal((CHAINS,self.N));z=np.empty_like(r,dtype=complex);n=self.i0
        z[:,n]=r[:,n];z[:,n+1:]=(r[:,n+1:]+1j*r[:,n-1::-1])/np.sqrt(2);z[:,:n]=z[:,n+1:][:,::-1].conj();return z
    def initial(self,rng):
        q=self.noise(rng)[None]/np.sqrt(self.linear)
        q[:,:,self.i0]+=self.b[:,None]*np.array([1.,-1.,0.,.5])[None]
        return q
    def defect(self,X):
        Y,KY=self.field(np.stack([X,X*self.K]))
        sq,ab,cube=self.modes(np.stack([Y*Y,Y*KY,Y**3]))
        return (self.m-RS)[:,None,None]*X+self.g*(ab-.5*self.K*sq)-self.u*cube/6
    def coeff(self,h):
        a=np.exp(-self.linear*h);beta=-np.expm1(-self.linear*h)/self.linear;c=np.sqrt(-np.expm1(-2*self.linear*h)/self.linear);return a,beta,c
    def advance(self,X,a,beta,noise):
        return a*X+beta*self.defect(X)+noise
    def obs(self,X):
        p=X/np.sqrt(R);q=p[...,self.i0].real;y=p.copy();y[...,self.i0]=0
        yy=self.field(y);axes=(-3,-2,-1)
        A=np.sum(np.abs(y)**2,axis=-1);G=np.sum(np.abs(y)**2*self.K/(9*R*R),axis=-1)
        C=np.mean(yy**3,axis=axes);D4=np.mean(yy**4,axis=axes)
        p2=self.modes(yy**2);p2[...,self.i0]=0;s2=self.field(p2)
        B=np.sum(np.abs(p2)**2,axis=-1);E5=np.mean(s2*yy**3,axis=axes)
        # Exact normalized physical derivative; de-aliased grid P>4R.
        grad2=sum(self.field(y*(1j*self.keys[:,j]/R))**2 for j in range(3))
        R2=np.mean(s2*grad2,axis=axes)
        b=-TAUS[:,None]*q-q**3/18-q*A/6-C/18+self.a*G
        Z=A+q*q
        Lf=-self.a*G-self.c*TAUS[:,None]*A-self.c**2*TAUS[:,None]*C/2-self.c*(3*q*q*A+3*q*C+D4)/18-self.c**2*(3*q*q*C+3*q*B+E5)/36+self.a*self.c**2*R2/2+self.c*(self.N-1)/V
        f=self.c*A/2+self.c**2*C/6
        return np.stack([q,A,G,C,D4,B,E5,R2,Z,b,f,Lf],axis=-1)
def checkpoint(out, rng, xc, xf, modesums, square, obs, low, completed, stat_count, coarse_step):
    """Write state and all accumulated observations atomically. No physical operations."""
    tmp=out/"CHECKPOINT.tmp"
    with open(tmp,"wb") as f:
        np.savez_compressed(f,xc=xc,xf=xf,full_sum=modesums,full_square_sum=square,
            physical_scalar=np.asarray(obs),low_modes=np.asarray(low),
            rng_json=np.array(json.dumps(rng.bit_generator.state)),
            completed_step_updates=completed,stat_count=stat_count,coarse_step=coarse_step,
            size_R=R,seed=SEED)
        f.flush(); os.fsync(f.fileno())
    os.replace(tmp,out/"CHECKPOINT.npz")
    receipt={"scope":"checkpoint of original matched static development only",
        "completed_step_updates":completed,"coarse_step":coarse_step,
        "cap":LIMIT,"size_R":R,"seed":SEED,"partial":completed!=LIMIT}
    tmp=out/"CHECKPOINT_RECEIPT.tmp"
    with open(tmp,"w") as f:
        json.dump(receipt,f,indent=2);f.flush();os.fsync(f.fileno())
    os.replace(tmp,out/"CHECKPOINT_RECEIPT.json")
    try:
        fd=os.open(out,os.O_DIRECTORY)
        try:os.fsync(fd)
        finally:os.close(fd)
    except OSError: pass
    return receipt

def run(outdir):
    # Invocation must follow explicit user approval. This program never reruns.
    out=Path(outdir)
    if out.exists():raise SystemExit("output exists; no reruns")
    out.mkdir(parents=True)
    rng=np.random.default_rng(SEED);m=Model();xc=m.initial(rng);xf=xc.copy()
    ac,bc,cc=m.coeff(H);af,bf,cf=m.coeff(H/2)
    obs=[];low=[];modesums=np.zeros((2,len(TAUS),CHAINS,m.N),complex);square=np.zeros_like(modesums.real)
    completed=0;stat_count=0;start=time.time()
    checkpoint(out,rng,xc,xf,modesums,square,obs,low,completed,stat_count,0)
    try:
        for k in range(COARSE):
            z1=m.noise(rng)[None];z2=m.noise(rng)[None]
            xf=m.advance(xf,af,bf,cf*z1);completed+=len(TAUS)*CHAINS
            xf=m.advance(xf,af,bf,cf*z2);completed+=len(TAUS)*CHAINS
            xc=m.advance(xc,ac,bc,af*cf*z1+cf*z2);completed+=len(TAUS)*CHAINS
            if not (np.isfinite(xc).all() and np.isfinite(xf).all() and np.max(np.linalg.norm(xc,axis=-1))<20 and np.max(np.linalg.norm(xf,axis=-1))<20):raise FloatingPointError("frozen norm/finite stop")
            # Strict cap and equal endpoint times: first retained coarse step is 1334, physical time 64.032.
            if k+1>=FIRST:
                pair=np.stack([xc,xf]);modesums+=pair;square+=np.abs(pair)**2;stat_count+=1
                obs.append(np.stack([m.obs(xc),m.obs(xf)]))
                if (k+1-FIRST)%4==0:low.append(pair[...,m.low])
            if (k+1)%250==0:
                checkpoint(out,rng,xc,xf,modesums,square,obs,low,completed,stat_count,k+1)
                print(k+1,completed,round(time.time()-start,2),flush=True)
    finally:
        np.savez_compressed(out/"STATIC_DEVELOPMENT.npz",physical_scalar=np.asarray(obs),low_modes=np.asarray(low),full_sum=modesums,full_square_sum=square,keys=m.keys,K=m.K,low_indices=m.low,taus=TAUS,rs=RS,stat_count=stat_count)
        (out/"RECEIPT.json").write_text(json.dumps({"scope":"original zero-field development only, not exact stationarity/continuum or Gate D", "completed_step_updates":completed,"cap":LIMIT,"coarse_complete":completed==LIMIT,"size_R":R,"physical_step_coarse":H*R*R,"physical_step_fine":H*R*R/2,"seed":SEED,"first_coarse_retained_step":FIRST,"scalar_columns":["q","A","G","C","D4","B","E5","R2","Z","b_q","f","Lf"],"step_coarse":H,"step_fine":H/2,"elapsed_s":time.time()-start},indent=2))
    assert completed==LIMIT
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--R",type=int,choices=[6],required=True);p.add_argument("--out",required=True);p.add_argument("--authorized-replacement-R6",action="store_true")
    args=p.parse_args()
    if not args.authorized_replacement_R6:raise SystemExit("explicit new user authorization for replacement R6 required")
    configure(args.R)
    run(args.out)

