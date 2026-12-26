"""Projected leading signed continuous likelihood terms (polygonal development)."""
from odd_cubic_cov import *
from wicks_score_control import quadratic_tilt
from stratonovich_pair import strato
hcoef=aq+trq/4-c1/2

def term(Y):
    ae=.5*np.sum(hcoef[None]*(abs(Y[0])**2-abs(Y[-1])**2),axis=1)
    def init_even(Z):return part(Z,0)-np.mean(fields(Z)**4-6*trq*fields(Z)**2+3*trq**2,axis=(-3,-2,-1))/24
    te=.5*(init_even(Y[0])+init_even(Y[-1]))
    ao,to=direct(Y)
    return np.column_stack([ae,ae*te,ao*to])

def expected(M,C,dt):
    n=len(M)-1;Q=np.zeros((N,n+1,n+1));Q[:,0,0]=.5*hcoef;Q[:,-1,-1]=-.5*hcoef
    a=.5*np.sum(hcoef[None]*(abs(M[0])**2-abs(M[-1])**2),axis=1)
    def avg(P,V):
        return .5*(initpoly(P[0],V[:,0,0],fields(P[0]))+initpoly(P[-1],V[:,-1,-1],fields(P[-1])))
    h=.0001
    Mp,Cp=quadratic_tilt(M,C,Q,h);Mm,Cm=quadratic_tilt(M,C,Q,-h)
    qprod=a*avg(M,C)+(avg(Mp,Cp)-avg(Mm,Cm))/(2*h)
    odd=project(M,C)
    return np.column_stack([a,qprod,odd])

def run(seed,dt=.002,outer=8,pairs=4):
    rng=np.random.default_rng(seed);n=round(.016/dt);_,Pc=camera_operator(dt);C=covariances(dt)
    phases=np.array([np.exp(1j*np.pi*(keys[:,0]*i+keys[:,1]*j))for i in range(2)for j in range(2)])
    vals=[];start=time.time()
    for i in range(0,outer,2):
        B=min(2,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt);pred=expected(M,C,dt)
        rows=[]
        for kk in range(pairs):
            hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
            p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
            Y=(M[:,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            Y2=(M[:,None,:,:]*phases[None,:,None,:]+H[::-1,None,:,:]).reshape(n+1,-1,N)
            V=np.concatenate([Y,Y2],axis=1)
            a=strato(V,dt)[:,0].reshape(8,B).mean(0)
            t=term(V).reshape(8,B,3).mean(0)
            ctrl=t-pred
            rows.append(np.column_stack([a,a-ctrl[:,0],a-ctrl[:,0]-ctrl[:,1],a-ctrl.sum(1),*ctrl.T]))
        vals.append(np.stack(rows,axis=1));print(seed,i+B,time.time()-start,flush=True)
    V=np.concatenate(vals);v=V.var(axis=1,ddof=1).mean(axis=0)
    out=dict(scope='polygon continuous likelihood development only; leading even quadratic and odd cubic covariance controls',seed=seed,dt=dt,outer=outer,pairs=pairs,variance=v.tolist(),gains=(v[0]/v[:4]).tolist(),control_means=V[:,:,4:].mean(axis=(0,1)).tolist(),control_SE=(V[:,:,4:].mean(1).std(axis=0,ddof=1)/np.sqrt(outer)).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'strato_control_{seed}.npz',values=V);print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    ret=[]
    for seed,dt in [(202612270513,.002),(202612270514,.001)]:
        ret.append(run(seed,dt));(here/'strato_quadratic_control.json').write_text(json.dumps(ret,indent=2)+'\n')
