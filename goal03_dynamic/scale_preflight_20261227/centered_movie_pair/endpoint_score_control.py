"""Gaussian endpoint-tilt derivative for second-order conditional score products."""
from analytic_log_control import *

def expected_part(Y,v,k):
    Y=np.ascontiguousarray(Y); x=np.empty(len(Y),complex)
    diff=1/q-v
    prec=np.ascontiguousarray(np.divide(1.,diff,out=np.full_like(diff,np.inf),where=diff!=0))
    assert lib.eval(len(Y),len(raw[k])//16,bytes(raw[k]),Y.ctypes.data,prec.ctypes.data,x.ctypes.data)==0
    assert np.max(abs(x.imag))<1e-10
    return x.real

def stats_both(Y,v,r2):
    De,Do,di,dnorm,Yf=stats(Y,v,r2)
    mu2=fftn(Yf**2,axes=(-3,-2,-1))/13**3
    L=-.5*mu2[:,grididx[0],grididx[1],grididx[2]]
    L[:,np.arange(N),np.arange(N)]+=c1-v.sum()/2
    Ol=2*dk[None]*Y[:,safe]*mask[None]
    # <even,odd> ranks 0,1,2 (rank 3 odd is zero)
    cross=(De.conj()*Do).real
    cross+=np.sum((L.conj()*Ol).real*v[None,None,:],axis=2)
    cross-=Y[:,61,None].real*np.sum(dk*v[None,:]*v[safe]*mask,axis=1)[None,:]
    dcross=np.sum(r2[None,:]*cross,axis=1)
    doi=2*dk[np.arange(N),np.arange(N)][None,:]*Y[:,61,None].real
    return De,Do,di,doi,dnorm,dcross,Yf

def expected_logs(M,dt,C):
    n=len(M)-1; aa=np.exp(-q*dt); bb=np.sqrt(-np.expm1(-2*q*dt)/q);r=(1-aa)/(q*bb);r2=r*r;t=r/bb
    st=[stats_both(M[j],C[:,j,j],r2)for j in range(n+1)]
    out=[]
    for rev in (False,True):
        idx=list(range(n+1))[::(-1 if rev else 1)]
        j=idx[0];v=C[:,j,j]
        e=initpoly(M[j],v,st[j][-1]);o=expected_part(M[j],v,1)
        for p,z in zip(idx,idx[1:]):
            De,Do,di,doi,dnorm,dcross,_=st[p]
            mu=M[z]-aa*M[p];cov=C[:,p,z]-aa*C[:,p,p]
            e+=np.sum(t[None,:]*((De.conj()*mu).real+di[:,None]*cov[None,:]),axis=1)-.5*dnorm
            o+=np.sum(t[None,:]*((Do.conj()*mu).real+doi*cov[None,:]),axis=1)-dcross
        out.append(np.column_stack([e,o]))
    return .5*(out[0]-out[1])

def raw_logs(Y,dt):
    n=len(Y)-1;aa=np.exp(-q*dt);bb=np.sqrt(-np.expm1(-2*q*dt)/q);r=(1-aa)/(q*bb)
    X=Y[:-1];z=(Y[1:]-aa*X)/bb
    D,O=centered_drift(X)
    E=part(X[0],0)-np.mean(fields(X[0])**4-6*trq*fields(X[0])**2+3*trq**2,axis=(-3,-2,-1))/24
    Olog=part(X[0],1)
    E+=np.sum(dot(r*D,z)-.5*(dot(r*D,r*D)+dot(r*O,r*O)),axis=0)
    Olog+=np.sum(dot(r*O,z)-dot(r*D,r*O),axis=0)
    U=2.2-.25*(dot(Y[0],Y[0])+dot(Y[-1],Y[-1])+2*b*b)
    V=-.5*b*(Y[0,:,61]+Y[-1,:,61]).real
    return np.column_stack([E,Olog,U,V,E*U+Olog*V])

def tilt(M,C,d):
    # normalize exp(d * U), U=-1/4(|Y0|²+|YT|²)+const
    ii=[0,len(M)-1];s=C[:,:,ii];S=s[:,ii,:]
    T=np.linalg.solve(np.eye(2)[None]+d/2*S,np.transpose(s,(0,2,1)))
    Cp=C-d/2*np.einsum('ktj,kjs->kts',s,T)
    P=M-d/2*np.einsum('kjt,jbk->tbk',T,M[ii])
    return P,Cp

def projected_product(M,dt,C,h=.0001):
    L=expected_logs(M,dt,C)
    U=2.2-.25*(dot(M[0],M[0])+dot(M[-1],M[-1])+C[:,0,0].sum()+C[:,-1,-1].sum()+2*b*b)
    V=-.5*b*(M[0,:,61]+M[-1,:,61]).real
    Mp,Cp=tilt(M,C,h);Mm,Cm=tilt(M,C,-h)
    dU=(expected_logs(Mp,dt,Cp)[:,0]-expected_logs(Mm,dt,Cm)[:,0])/(2*h)
    shift=-.5*b*(C[61,:,0]+C[61,:,-1]); Mp=M.copy();Mm=M.copy()
    Mp[:,:,61]+=h*shift[:,None];Mm[:,:,61]-=h*shift[:,None]
    dV=(expected_logs(Mp,dt,C)[:,1]-expected_logs(Mm,dt,C)[:,1])/(2*h)
    return L,U*L[:,0]+V*L[:,1]+dU+dV, np.column_stack([U*L[:,0],V*L[:,1],dU,dV])

def run(seed,dt,outer=12,pairs=6):
    rng=np.random.default_rng(seed);n=round(.016/dt);A,Pc=camera_operator(dt);C=covariances(dt)
    phases=np.array([np.exp(1j*np.pi*(keys[:,0]*i+keys[:,1]*j))for i in range(2)for j in range(2)])
    vals=[];means=[];aud=[];start=time.time()
    for i in range(0,outer,2):
        B=min(2,outer-i)
        x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
        pred=exact_signed(M,dt,C); L,proj,components=projected_product(M,dt,C)
        if i==0:
            L2,proj2,c2=projected_product(M,dt,C,h=.00003)
            zero=np.zeros_like(C)
            rz=(raw_logs(M,dt)[:,:2]-raw_logs(M[::-1],dt)[:,:2])/2
            zerr=np.max(abs(expected_logs(M,dt,zero)-rz))
            aud.append(dict(zero_error=float(zerr),even_agreement=float(np.max(abs(L[:,0]-pred[:,0]))),step_error=float(np.max(abs(proj2-proj)))))
            assert zerr<1e-10 and np.max(abs(L[:,0]-pred[:,0]))<1e-10
        rows=[]
        for k in range(pairs):
            hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
            p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
            Y=(M[:,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            W=(M[::-1,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            P1,Q1=np.split(evalpath(np.concatenate([Y,W],axis=1),dt),2)
            R1,R2=np.split(raw_logs(np.concatenate([Y,W],axis=1),dt),2)
            S1,S2=np.split(evaluate_logs(np.concatenate([Y,W],axis=1),dt),2)
            diff=((P1-Q1)/2).reshape(4,B,3);r=((R1-R2)/2).reshape(4,B,5);sc=((S1-S2)/2).reshape(4,B,2)
            ctr=diff[:,:,1]+2.2*diff[:,:,0]
            f=ctr-sc[:,:,1]+pred[None,:,1]
            old=f-pred[None,:,2]*(r[:,:,0]-pred[None,:,0])
            new=f-(r[:,:,4]-proj[None,:])
            rows.append(np.column_stack([ctr[0],ctr.mean(0),f.mean(0),old.mean(0),new.mean(0),r[:,:,4].mean(0),proj]))
        vals.append(np.stack(rows,axis=1));means.append(components)
        print(seed,i+B,'elapsed',time.time()-start,flush=True)
    V=np.concatenate(vals);v=V.var(axis=1,ddof=1).mean(axis=0)
    d=V[:,:,5]-V[:,:,6]
    out=dict(scope='finite nu3 exponential-Euler development, exact endpoint tilt identity, symmetric numerical derivative only, not physical KL',seed=seed,dt=dt,outer=outer,pairs=pairs,variance=v.tolist(),gains=(v[1]/v[:5]).tolist(),product_null_mean=float(d.mean()),product_null_SE=float(d.mean(axis=1).std(ddof=1)/np.sqrt(outer)),audits=aud,mean_product_components=np.concatenate(means).mean(axis=0).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'endpoint_{seed}.npz',values=V)
    print(json.dumps(out),flush=True);return out

if __name__=='__main__':
    out=[]
    for seed,dt in [(202612270506,.001),(202612270507,.0005)]:
        out.append(run(seed,dt));(here/'endpoint_score_control.json').write_text(json.dumps(out,indent=2)+'\n')
