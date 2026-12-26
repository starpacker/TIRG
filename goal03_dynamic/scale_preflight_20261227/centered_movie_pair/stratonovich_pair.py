"""Continuous Girsanov identity, polygonal symmetric integrals development (not finite law)."""
from endpoint_score_control import *

# Exact polynomial line integral for cubic defect and quadratic active term along linear interpolation.
def strato(Y,dt):
    X=Y[:-1];W=Y[1:];Dy=W-X
    # 2-node Gauss-Legendre exact for polynomial of degree <=3
    ze=.5-.5/np.sqrt(3); a1,b1=centered_drift(X+ze*Dy);a2,b2=centered_drift(W-ze*Dy)
    le=np.sum(dot((a1+a2)/2,Dy),axis=0)
    lo=np.sum(dot((b1+b2)/2,Dy),axis=0)
    # Exact time-integral over polygon of polynomial degree <=6 with 4-node GL
    nd,wt=np.polynomial.legendre.leggauss(4);nd=(nd+1)/2;wt=wt/2
    Ee=np.zeros(Y.shape[1]);Eo=Ee.copy();Se=Ee.copy();So=Ee.copy()
    trace_o=2*np.sum(dk[np.arange(N),np.arange(N)])
    for z,w in zip(nd,wt):
        Z=X+z*Dy;D,O=centered_drift(Z)
        divD=N*(c1-.5*dot(Z,Z)); divO=trace_o*Z[...,61].real
        e=.5*dot(D,q*Z)-.25*(dot(D,D)+dot(O,O))-.5*divD
        o=.5*dot(O,q*Z)-.5*dot(D,O)-.5*divO
        se=.5*(dot(Z,D-q*Z)+b*O[...,61].real+N)
        so=.5*(dot(Z,O)+b*(D[...,61]-q[61]*Z[...,61]).real)
        Ee+=dt*w*np.sum(e,axis=0);Eo+=dt*w*np.sum(o,axis=0)
        Se+=dt*w*np.sum(se,axis=0);So+=dt*w*np.sum(so,axis=0)
    i0=initial(Y[0]);it=initial(Y[-1])
    even=.5*(i0+it)+np.stack([Ee+Eo,Ee-Eo])
    odd=.5*(i0-it)+.5*np.stack([le+lo,le-lo])
    U=2.2-.25*(dot(Y[0],Y[0])+dot(Y[-1],Y[-1])+2*b*b)
    V=-.5*b*(Y[0,:,61]+Y[-1,:,61]).real
    score=np.stack([U+Se+V+So,U+Se-V-So])
    a=np.exp(even)*np.sinh(odd);m=np.exp(even)*np.cosh(odd)
    return np.column_stack([a.mean(axis=0),(a*score).mean(axis=0),m.mean(axis=0),odd[0],odd[1],.5*(odd[0]+odd[1])])

def run(seed,dt,outer=12,pairs=5):
    rng=np.random.default_rng(seed);n=round(.016/dt);A,Pc=camera_operator(dt)
    phases=np.array([np.exp(1j*np.pi*(keys[:,0]*i+keys[:,1]*j))for i in range(2)for j in range(2)])
    vals=[];audit=[];start=time.time()
    for i in range(0,outer,2):
        B=min(2,outer-i);x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        sp,xp,ep=projection(x,z,eta,'camera',Pc);M=oupath(sp,xp,dt)
        rows=[]
        for k in range(pairs):
            hx=realnoise(rng,B);hz=np.array([realnoise(rng,B)for _ in range(n)]);he=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
            p0,p1,pe=projection(hx,hz,he,'camera',Pc);H=oupath(hx-p0,hz-p1,dt)
            # direct reversal a(Y), then pair hidden time reversal and spatial phases.
            Y=(M[:,None,:,:]*phases[None,:,None,:]+H[:,None,:,:]).reshape(n+1,-1,N)
            Y2=(M[:,None,:,:]*phases[None,:,None,:]+H[::-1,None,:,:]).reshape(n+1,-1,N)
            V=np.concatenate([Y,Y2],axis=1)
            st=strato(V,dt).reshape(2,4,B,6)
            f,r=np.split(evalpath(np.concatenate([V,V[::-1]],axis=1),dt),2)
            ee=(f-r)/2
            ee=np.column_stack([ee[:,0],ee[:,1]+2.2*ee[:,0]]).reshape(2,4,B,2)
            if i==0 and k==0:
                sr=strato(V[::-1],dt).reshape(2,4,B,6)
                audit.append(dict(a_reverse=float(np.max(abs(sr[...,0]+st[...,0]))),ap_reverse=float(np.max(abs(sr[...,1]+st[...,1]))),m_reverse=float(np.max(abs(sr[...,2]-st[...,2])))))
                assert max(audit[-1].values())<1e-10
            rows.append(np.stack([ee[0,0],ee[0].mean(0),ee.mean((0,1)),st[0,0,:,:2],st[0,:,:,:2].mean(0),st[:,:,:,:2].mean((0,1))],axis=1))
        vals.append(np.stack(rows,axis=1));print(seed,i+B,time.time()-start,flush=True)
    V=np.concatenate(vals);out=dict(scope='polygon interpolation continuous Girsanov development (not exact finite numerical law, no stationary or continuum certification)',seed=seed,dt=dt,outer=outer,pairs=pairs,policies=['EE_direct','EE_phase','EE_phase_hidden_reverse','strato_direct','strato_phase','strato_phase_hidden_reverse'],results={str(i):summary(V[:,:,i])for i in range(6)},audit=audit,elapsed=time.time()-start)
    np.savez_compressed(here/f'strato_{seed}.npz',values=V)
    print(json.dumps(out),flush=True);return out
if __name__=='__main__':
    out=[]
    for seed,dt in [(202612270510,.001),(202612270511,.0005)]:
        out.append(run(seed,dt));(here/'stratonovich_pair.json').write_text(json.dumps(out,indent=2)+'\n')
