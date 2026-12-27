"""Actual stationary-current upper candidates: symmetric triad gradients, only old unordered data."""
from static_drift_moment_diagnostic import *
from pathlib import Path
HERE=Path(__file__).parent
def setup(M):
    p=M.keys[:,None,:]-M.keys[None,:,:];r=M.R
    tab=np.full((2*r+1,)*3,-1,int);tab[tuple((M.keys+r).T)]=np.arange(M.N);ok=np.all(abs(p)<=r,axis=-1)
    j=np.full(ok.shape,-1,int);j[ok]=tab[tuple((p[ok]+r).T)]
    ip,iq=np.nonzero(j>=0);il=j[ip,iq]
    K=np.stack([M.K[ip],M.K[iq],M.K[il]],axis=1)
    c=(K.sum(1)[:,None]-2*K)/2
    coeff=[]
    for exp in (0,1,2,-1):
        w=(K+M.m[0])**exp;coeff.append(np.sum(w*c,axis=1)/w.sum(1))
    # Permutation symmetric, therefore true Fourier gradient of cubic potential.
    coeff.extend([np.sqrt((K*K).mean(1)),np.min(K,axis=1),np.max(K,axis=1)])
    coeff=np.array(coeff)*M.g
    starts=np.r_[0,np.flatnonzero(np.diff(ip))+1];assert len(starts)==M.N
    return ip,iq,il,coeff,starts,c[:,0]*M.g
def get(M,X,pre):
    _,iq,il,C,Ss,A=pre
    prod=X[:,iq]*X[:,il]
    G=np.stack([np.add.reduceat(prod*v[None,:],Ss,axis=1)for v in C],axis=1)
    active=np.add.reduceat(prod*A[None,:],Ss,axis=1)
    F,KF=M.field(np.stack([X,M.K*X]));sq,ab=M.modes(np.stack([F*F,F*KF]));exact=M.g*(ab-.5*M.K*sq)
    assert np.allclose(active,exact,atol=1e-9,rtol=1e-8)
    constant=np.zeros_like(X);constant[:,M.i0]=1
    G=np.concatenate([G,constant[:,None],X[:,None]],axis=1)
    return active,G
def check(M,X,pre):
    # Fourier polynomial gradient tested using directional FD of real scalar triad functional.
    ip,iq,il,C,_,_=pre;a,G=get(M,X,pre)
    p=ip[0];direction=np.zeros_like(X);direction[:,M.i0]=1;h=1e-6
    def F(X):
        # ∑_p X_-p ∑_{q+l=p} C(p,q,l) X_q X_l /3
        return np.stack([(X[:,M.N-1-ip]*X[:,iq]*X[:,il]*c).sum(1).real/3 for c in C],axis=1)
    fd=(F(X+h*direction)-F(X-h*direction))/(2*h);err=float(np.max(abs(fd-G[:,:len(C),M.i0].real)))
    assert err<1e-8,err
    print('symmetric gradient FD',M.R,err,flush=True)
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;pre=setup(M);v=np.arange(M.N)-M.i0;check(M,(.001*np.cos(v)+.001j*np.sin(v))[None,:],pre)
    roots=[];pins=[]
    for seed in SEEDS[R]:
        p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];lev=[]
        for l in range(2):
          ch=[]
          for c in range(N):
            X=snap[l,:,c,:];rows=[]
            for j in range(0,len(X),4):
                a,g=get(M,X[j:j+4],pre);o=np.concatenate([a[:,None],g],axis=1)
                rows.append((o@o.conj().transpose(0,2,1)).real)
            ch.append(np.concatenate(rows).mean(0))
          lev.append(ch)
        roots.append(lev)
    Q=np.array(roots);out=[]
    for held in range(2):
        T=Q[1-held,1].mean(0);s=np.maximum(np.sqrt(np.diag(T)[1:]),1e-20);G=T[1:,1:]/s[:,None]/s[None,:]
        # fixed weak ridge; true gradients remain exact irrespective fit and static law.
        beta=np.linalg.solve(G+1e-5*np.eye(len(s)),T[0,1:]/s)/s
        lev=[]
        for l in range(2):
            rows=[]
            for C in Q[held,l]:
                raw=C[0,0];naive=np.array([1,-1]+[0]*(len(s)-1));fit=np.r_[1,-beta]
                rows.append([float(raw),float(naive@C@naive),float(fit@C@fit)])
            lev.append(rows)
        out.append(dict(held=held,beta=beta.tolist(),coarse_fine_chain_norm2=lev))
        print(R,held,'fine actual norm² raw/symmetric/fit',np.array(lev[1]).mean(0).tolist(),flush=True)
    (HERE/f'R{R}_static_active_triad_hodge.json').write_text(json.dumps(dict(R=R,scope='actual stationary Hodge upper via arbitrary symmetric gradient, only old static finite-step plug-in, not population certified',raw_sha256=pins,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in PARAM:main(R)
