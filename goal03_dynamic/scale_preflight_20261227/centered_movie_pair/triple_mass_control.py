"""Third-order mass derivative product via Gaussian endpoint tilt of exact cubic covariance."""
from strato_full_quadratic import *
from endpoint_score_control import tilt

def triple(M,C,dt,h=.0001):
    p=project(M,C)
    U=2.2-.25*(dot(M[0],M[0])+dot(M[-1],M[-1])+C[:,0,0].sum()+C[:,-1,-1].sum()+2*b*b)
    Mp,Cp=tilt(M,C,h);Mm,Cm=tilt(M,C,-h)
    return U*p+(project(Mp,Cp)-project(Mm,Cm))/(2*h)

def run3(seed,dt,outer=10,pairs=5):
    rng=np.random.default_rng(seed);n=round(.016/dt);_,Pc=camera_operator(dt);C=covariances(dt)
    phases=np.array([np.exp(1j*np.pi*(keys[:,0]*i+keys[:,1]*j))for i in range(2)for j in range(2)])
    vals=[];aud=[];start=time.time()
    for i in range(0,outer,2):
        B=min(2,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
        p=triple(M,C,dt);ed=project_even(M,C,dt)[:,1];os=project_score(M,C,dt).sum(1)
        if i==0:
            au=np.max(abs(p-triple(M,C,dt,.00003)));aud.append(float(au))
        rows=[]
        for k in range(pairs):
            hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
            p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
            Y=(M[:,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            Y2=(M[:,None,:,:]*phases[None,:,None,:]+H[::-1,None,:,:]).reshape(n+1,-1,N)
            V=np.concatenate([Y,Y2],axis=1)
            a=strato(V,dt)[:,1].reshape(8,B).mean(0)
            ao,to=direct(V)
            U=2.2-.25*(dot(V[0],V[0])+dot(V[-1],V[-1])+2*b*b)
            raw=(ao*to*U).reshape(8,B).mean(0);ctr=raw-p
            tc=term(V);ae=tc[:,0];_,se,so=even_score_direct(V,dt)
            lead=np.column_stack([ae*se,ao*so]).reshape(8,B,2).mean(0)-np.column_stack([ed,os])
            rows.append(np.column_stack([a,a-ctr,a-lead.sum(1),a-ctr-lead.sum(1),ctr,*lead.T]))
        vals.append(np.stack(rows,axis=1));print(seed,i+B,time.time()-start,flush=True)
    V=np.concatenate(vals);v=V.var(axis=1,ddof=1).mean(0)
    out=dict(scope='third-order endpoint weighted cubic×cubic product control, polygon continuous comparison development',seed=seed,dt=dt,outer=outer,pairs=pairs,variance=v.tolist(),gain=(v[0]/v[:4]).tolist(),null_means=V[:,:,4:].mean(axis=(0,1)).tolist(),null_SE=(V[:,:,4:].mean(1).std(axis=0,ddof=1)/np.sqrt(outer)).tolist(),projection_step_audit=aud,elapsed=time.time()-start)
    np.savez_compressed(here/f'triple_mass_{seed}.npz',values=V);print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed,dt in [(202612270520,.002),(202612270521,.001)]:
        out.append(run3(seed,dt,8,4));(here/'triple_mass_control.json').write_text(json.dumps(out,indent=2)+'\n')
