"""Second-order conditional control using all quadratic/linear Wick score terms."""
from endpoint_score_control import *

def score_kernel(dt):
    n=round(.016/dt);aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q);r=(1-aa)/(q*bb);r2=r*r;t=r/bb
    v=1/q;W=np.sum(r2*v)
    Q=np.zeros((N,n+1,n+1));L=np.zeros(n+1);c=2.2-b*b/2
    Q[:,0,0]-=.5;L[0]-=b
    for p in range(n):
        z=p+1
        Q[:,p,p]+=t*aa+c1*r2+b*r2[61]*(G*K-b/2)-.5*(trq*r2+W)
        Q[:,p,z]-=.5*t;Q[:,z,p]-=.5*t
        c+=-r2[61]*b*(b+b**3/6)+.5*W*trq
        L[p]+=b*t[61]*aa[61]+r2[61]*(b*c1-b-b**3/6-.5*b*trq)
        L[p]+=np.sum(2*r2*dk[np.arange(N),np.arange(N)]*v)+r2[61]*np.sum(dk[61]*v)
        L[z]-=b*t[61]
    # Time-even (reversal invariant) approximation to exact score.
    return (Q+Q[:,::-1,::-1])/2,(L+L[::-1])/2,c

def quadratic_tilt(M,C,Q,d):
    n=len(M);P=np.eye(n)[None]-2*d*(C@Q)
    Cp=np.linalg.solve(P,C)
    Mout=np.linalg.solve(P,np.transpose(M,(2,0,1))).transpose(1,2,0)
    return Mout,Cp

def kernel_score(Y,Q,L,c):
    y=Y.transpose(2,0,1)
    U=c+np.einsum('ktb,kts,ksb->b',y.conj(),Q,y).real
    V=L@Y[:,:,61].real
    return U,V

def project(M,C,dt,Q,L,c,h=.0001):
    LOG=expected_logs(M,dt,C)
    U,V=kernel_score(M,Q,L,c)
    U+=np.sum(Q*C)
    Mp,Cp=quadratic_tilt(M,C,Q,h);Mm,Cm=quadratic_tilt(M,C,Q,-h)
    dU=(expected_logs(Mp,dt,Cp)[:,0]-expected_logs(Mm,dt,Cm)[:,0])/(2*h)
    shift=C[61]@L;Mp=M.copy();Mm=M.copy()
    Mp[:,:,61]+=h*shift[:,None];Mm[:,:,61]-=h*shift[:,None]
    dV=(expected_logs(Mp,dt,C)[:,1]-expected_logs(Mm,dt,C)[:,1])/(2*h)
    return LOG,U*LOG[:,0]+V*LOG[:,1]+dU+dV

def run2(seed,dt,outer=16,pairs=6):
    rng=np.random.default_rng(seed);n=round(.016/dt);A,Pc=camera_operator(dt);C=covariances(dt);Q,L,c=score_kernel(dt)
    phases=np.array([np.exp(1j*np.pi*(keys[:,0]*i+keys[:,1]*j))for i in range(2)for j in range(2)])
    vals=[];aud=[];start=time.time()
    for i in range(0,outer,2):
        B=min(2,outer-i)
        x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
        pred=exact_signed(M,dt,C);_,p0,_=projected_product(M,dt,C);_,p1=project(M,C,dt,Q,L,c)
        if i==0:
            _,p2=project(M,C,dt,Q,L,c,h=.00003)
            aud.append(float(np.max(abs(p2-p1))))
        rows=[]
        for k in range(pairs):
            hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
            p,x0,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p,hz-x0,dt)
            Y=(M[:,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            W=(M[::-1,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            full=np.concatenate([Y,W],axis=1)
            P1,Q1=np.split(evalpath(full,dt),2)
            R1,R2=np.split(raw_logs(full,dt),2)
            S1,S2=np.split(evaluate_logs(full,dt),2)
            uv=np.column_stack(kernel_score(full,Q,L,c))
            U1,U2=np.split(uv,2)
            # For time-even kernel, the two orientations may differ with common H.
            rr1=R1[:,0]*U1[:,0]+R1[:,1]*U1[:,1]
            rr2=R2[:,0]*U2[:,0]+R2[:,1]*U2[:,1]
            diff=((P1-Q1)/2).reshape(4,B,3);r=((R1-R2)/2).reshape(4,B,5);sc=((S1-S2)/2).reshape(4,B,2)
            ctr=diff[:,:,1]+2.2*diff[:,:,0]
            f=ctr-sc[:,:,1]+pred[None,:,1]
            ep=f-(r[:,:,4]-p0[None,:])
            fullctrl=((rr1-rr2)/2).reshape(4,B)
            new=f-fullctrl+p1[None,:]
            rows.append(np.column_stack([ctr.mean(0),ep.mean(0),new.mean(0),fullctrl.mean(0)-p1,r[:,:,4].mean(0)-p0]))
        vals.append(np.stack(rows,axis=1));print(seed,i+B,time.time()-start,flush=True)
    V=np.concatenate(vals);v=V.var(axis=1,ddof=1).mean(axis=0)
    out=dict(scope='finite nu3 exponential-Euler development; full Wick quadratic/linear score product conditional Gaussian tilt',seed=seed,dt=dt,outer=outer,pairs=pairs,variance=v.tolist(),gains=(v[0]/v[:3]).tolist(),null_mean=V[:,:,3:].mean(axis=(0,1)).tolist(),null_SE=(V[:,:,3:].mean(axis=1).std(axis=0,ddof=1)/np.sqrt(outer)).tolist(),derivative_step_audit=aud,elapsed=time.time()-start)
    np.savez_compressed(here/f'wickscore_{seed}.npz',values=V)
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed,dt in [(202612270508,.001),(202612270509,.0005)]:
        out.append(run2(seed,dt));(here/'wicks_score_control.json').write_text(json.dumps(out,indent=2)+'\n')
