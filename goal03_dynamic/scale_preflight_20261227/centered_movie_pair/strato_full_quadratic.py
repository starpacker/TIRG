"""Full second order signed Stratonovich likelihood and first-order mass derivative controls."""
from odd_degreefive_cov import *
from strato_quadratic_control import hcoef,term,expected
from wicks_score_control import quadratic_tilt
from stratonovich_pair import strato

def even_integrand(Y):
    D,O=centered_drift(Y)
    div=N*(c1-.5*dot(Y,Y))
    E=.5*dot(D,q*Y)-.25*(dot(D,D)+dot(O,O))-.5*div
    S=.5*(dot(Y,D-q*Y)+b*O[...,61].real+N)
    return E,S

def even_score_direct(Y,dt):
    X=Y[:-1];W=Y[1:];d=W-X
    nd,wt=np.polynomial.legendre.leggauss(4);nd=(nd+1)/2;wt/=2
    e=np.zeros(Y.shape[1]);s=e.copy();o=e.copy()
    for x,w in zip(nd,wt):
        P=X+x*d
        ee,ss=even_integrand(P)
        D,O=centered_drift(P)
        so=.5*(dot(P,O)+b*(D[...,61]-q[61]*P[...,61]).real)
        e+=dt*w*ee.sum(0);s+=dt*w*ss.sum(0);o+=dt*w*so.sum(0)
    s+=2.2-.25*(dot(Y[0],Y[0])+dot(Y[-1],Y[-1])+2*b*b)
    o-=.5*b*(Y[0,:,61]+Y[-1,:,61]).real
    return e,s,o

def exp_even(M,C,dt):
    n=len(M)-1;nd,wt=np.polynomial.legendre.leggauss(4);nd=(nd+1)/2;wt/=2
    e=np.zeros(M.shape[1]);s=2.2-.25*(dot(M[0],M[0])+dot(M[-1],M[-1])+C[:,0,0].sum()+C[:,-1,-1].sum()+2*b*b)
    for p in range(n):
        z=p+1
        for u,w in zip(nd,wt):
            mean=(1-u)*M[p]+u*M[z]
            cross=(1-u)*C[:,:,p]+u*C[:,:,z];v=(1-u)*cross[:,p]+u*cross[:,z]
            D,O,diag,sq,Yf=stats(mean,v,np.ones(N))
            EDY=(D.conj()*mean).real+diag[:,None]*v[None,:]
            div=N*(c1-.5*(dot(mean,mean)+v.sum()))
            eg=.5*np.sum(q[None]*EDY,axis=1)-.25*sq-.5*div
            sg=.5*(np.sum(EDY-q[None]*(abs(mean)**2+v[None]),axis=1)+b*O[:,61].real+N)
            e+=dt*w*eg;s+=dt*w*sg
    return np.column_stack([e,s])

# score odd local cubic raw coefficients.
sc3=(pair[D[:,0],D[:,1]]+pair[D[:,0],D[:,2]]+pair[D[:,1],D[:,2]])/6-b/12
sc1=.5*(-c_b+b*(c1-q[61]))
def score_coeff(M,v,fullrank3=False):
    B=len(M);A=np.zeros((B,N),complex);B2=np.zeros((B,N,N),complex)
    id0=tri_lookup[np.full(N,61),np.arange(N)]
    A[:,61]=sc1+3*sc3[id0]@v
    k,l,m=L3.T
    x=3*sc3[L3i][None]*M[:,l]*M[:,m]
    for b0 in range(B):np.add.at(A[b0],k,x[b0])
    k,l,m=Q3.T;x=3*sc3[Q3i][None]*M[:,m]
    for b0 in range(B):np.add.at(B2[b0],(k,l),x[b0])
    # constant rank3 exactly cancels by reversal.
    T3=np.broadcast_to(sc3[None],(B,len(D))) if fullrank3 else np.zeros((B,len(D)))
    return A,B2,T3

def project_score(M,C,dt,fullrank3=False):
    n=len(M)-1; B=M.shape[1]
    A=np.zeros((B,N),complex);A[:,61]=-b/2
    B2=np.zeros((B,N,N),complex);T3=np.zeros((B,len(D)))
    out=contract(M,C,C[:,:,0],A,B2,T3)+contract(M,C,C[:,:,n],A,B2,T3)
    nd,wt=np.polynomial.legendre.leggauss(4);nd=(nd+1)/2;wt/=2
    for p in range(n):
        z=p+1
        for u,w in zip(nd,wt):
            mean=(1-u)*M[p]+u*M[z];cross=(1-u)*C[:,:,p]+u*C[:,:,z];v=(1-u)*cross[:,p]+u*cross[:,z]
            A,B2,T3=score_coeff(mean,v,fullrank3)
            out+=dt*w*contract(M,C,cross,A,B2,T3)
    return out

def project_even(M,C,dt):
    n=len(M)-1;Q=np.zeros((N,n+1,n+1));Q[:,0,0]=.5*hcoef;Q[:,-1,-1]=-.5*hcoef
    a=.5*np.sum(hcoef[None]*(abs(M[0])**2-abs(M[-1])**2),axis=1)
    h=.0001;Mp,Cp=quadratic_tilt(M,C,Q,h);Mm,Cm=quadratic_tilt(M,C,Q,-h)
    return a[:,None]*exp_even(M,C,dt)+(exp_even(Mp,Cp,dt)-exp_even(Mm,Cm,dt))/(2*h)

def run(seed,dt,outer=12,pairs=5):
    rng=np.random.default_rng(seed);n=round(.016/dt);_,Pc=camera_operator(dt);C=covariances(dt)
    phases=np.array([np.exp(1j*np.pi*(keys[:,0]*i+keys[:,1]*j))for i in range(2)for j in range(2)])
    vals=[];aud=[];start=time.time()
    for i in range(0,outer,2):
        B=min(2,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
        pred=expected(M,C,dt);ed=project_even(M,C,dt);od=project_dynamic(M,C,dt).sum(1);os=project_score(M,C,dt).sum(1)
        if i==0:
            # full score rank3 cancels; reversal checks for all newly projected products
            full=project_score(M,C,dt,True).sum(1)
            a=project_score(M[::-1],C,dt).sum(1)
            p=project_even(M[::-1],C,dt)
            aud.append(dict(score_rank3=float(np.max(abs(full-os))),score_reversal=float(np.max(abs(a+os))),even_reversal=float(np.max(abs(p+ed)))))
            assert max(aud[-1].values())<1e-9
        rows=[]
        for k in range(pairs):
            hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
            p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
            Y=(M[:,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            Y2=(M[:,None,:,:]*phases[None,:,None,:]+H[::-1,None,:,:]).reshape(n+1,-1,N)
            V=np.concatenate([Y,Y2],axis=1)
            a=strato(V,dt)[:,:2].reshape(8,B,2).mean(0)
            tc=term(V);ae=tc[:,0];ao,_=direct(V)
            ev,se,so=even_score_direct(V,dt);doo=dynamic(V,dt)
            cstatic=tc.reshape(8,B,3).mean(0)-pred
            cdy=np.column_stack([ae*ev,ao*doo,ae*se,ao*so]).reshape(8,B,4).mean(0)-np.column_stack([ed[:,0],od,ed[:,1],os])
            dstatic=a[:,0]-cstatic.sum(1)
            dnew=dstatic-cdy[:,0]-cdy[:,1]
            snew=a[:,1]-cdy[:,2]-cdy[:,3]
            rows.append(np.column_stack([a[:,0],dstatic,dnew,a[:,1],snew,cstatic.sum(1),*cdy.T]))
        vals.append(np.stack(rows,axis=1));print(seed,i+B,time.time()-start,flush=True)
    V=np.concatenate(vals);v=V.var(axis=1,ddof=1).mean(axis=0)
    out=dict(scope='full polynomial second order signed density and leading mass score controls on polygonal OU development',seed=seed,dt=dt,outer=outer,pairs=pairs,variance=v.tolist(),density_gains=(v[0]/v[:3]).tolist(),further_density_gain=float(v[1]/v[2]),score_gain=float(v[3]/v[4]),null_means=V[:,:,5:].mean(axis=(0,1)).tolist(),null_SE=(V[:,:,5:].mean(1).std(axis=0,ddof=1)/np.sqrt(outer)).tolist(),audits=aud,elapsed=time.time()-start)
    np.savez_compressed(here/f'strato_full_{seed}.npz',values=V);print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed,dt in [(202612270517,.002),(202612270518,.001)]:
        out.append(run(seed,dt,8,4));(here/'strato_full_quadratic.json').write_text(json.dumps(out,indent=2)+'\n')
