"""Fit true finite-active score defect residual ||j_t-delta_ref S||, not time arrow.
Cross-fit old authorized static roots. Independent gradient and skew weights."""
from actual_full_field_bidual_product import *
from scipy.optimize import least_squares

def evaluate_bank(G,obj,Y,P,act,pre,d):
    dr=P+(G.K+G.m[0])*Y;fd,Q,grad=obj.bank(Y,dr,P,pre)
    ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*Y[:,iq]*Y[:,il],starts,axis=1);F0[:,G.i0]-=mean
    jold=F0-np.einsum('k,nki->ni',d,grad);h=jold-act
    def S(v):return np.concatenate([dual_S(G,Y,v,pre)[:,None],skew_parts(obj,Y,dr,v)],1)
    Sh=S(h);delta0=F0-fd;deltaother=Q[:,-3:]-grad[:,-3:]
    Z=np.concatenate([delta0[:,None],deltaother],1)-Sh
    # All these are gradients of explicit scalar potentials; no new physical parameter.
    e0=np.broadcast_to(obj.e0,Y.shape);Y0=Y[:,G.i0,None]*e0;Yhi=Y*(G.K>45)
    H=np.stack([h,F0-act,e0,Y,Y0,Yhi],1)
    SH=np.stack([S(H[:,i])for i in range(H.shape[1])],2)
    V=np.concatenate([jold[:,None],H,Z,SH.reshape(len(Y),-1,G.N)],1)
    return (V@V.conj().transpose(0,2,1)).real

def coeff(u,v):
    return np.r_[1.,u,-v,np.outer(v,u).ravel()]
def solve(C,d,steps=8):
    nh=6;ns=4;u=np.zeros(nh);v=np.r_[1.,d[-3:]];history=[]
    # block coordinate descent over exact bilinear objective + fixed standardized ridge.
    def ls(base,M,target):
        G=M.T@C@M;p=M.T@C@base;s=np.maximum(np.sqrt(np.diag(G)),1e-12)
        R=G/s[:,None]/s[None,:];reg=1e-5*np.eye(len(s))
        # center small ridge on old parameter to prevent arbitrary huge null-space correction
        return np.linalg.solve(R+reg,-p/s+1e-5*s*target)/s
    for i in range(steps):
        B=coeff(np.zeros(nh),v);M=np.stack([coeff(np.eye(nh)[j],v)-B for j in range(nh)],1);u=ls(B,M,u)
        B=coeff(u,np.zeros(ns));M=np.stack([coeff(u,np.eye(ns)[j])-B for j in range(ns)],1);v=ls(B,M,v)
        c=coeff(u,v);history.append(float(np.sqrt(max(0,c@C@c))))
    return u,v,history

def main(R,stride=6):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];records=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];records.append((np.load(path)['snapshots'],rec['sha256']))
    # For each held root, start with the same fixed passive gradient and skew trial on both train and held; fit only other root actual residual norm.
    out=[]
    for held in range(2):
        d=np.array(du[held]['beta']);v0=np.r_[1.,d[-3:]];Cs=[]
        for k in range(2):
            data,sha=records[k];panels=[]
            for c in range(N):
                X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
                rr=[]
                for i in range(0,len(X),4):
                    x=X[i:i+4];y=Y[i:i+4];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0
                    rr.append(evaluate_bank(G,obj,y,P,act,pre,d))
                panels.append(np.concatenate(rr).mean(0))
            Cs.append(np.stack(panels));print(R,held,k,'bank',flush=True)
        u,v,hist=solve(Cs[1-held].mean(0),d);old=coeff(np.zeros(6),v0);new=coeff(u,v)
        z=Cs[held];oldr=np.sqrt(np.einsum('i,nij,j->n',old,z,old));newr=np.sqrt(np.maximum(0,np.einsum('i,nij,j->n',new,z,new)));print(R,held,'old/new',np.sqrt(np.mean(oldr**2)),np.sqrt(np.mean(newr**2)),u,v,flush=True)
        out.append(dict(root=SEEDS[R][held],sha=records[held][1],initial_dual_beta=d.tolist(),h_delta=u.tolist(),S_weights=v.tolist(),train=hist,held_old=float(np.sqrt(np.mean(oldr**2))),held_new=float(np.sqrt(np.mean(newr**2))),chain_old=oldr.tolist(),chain_new=newr.tolist()))
    (HERE/f'R{R}_actual_score_reference_refinement.json').write_text(json.dumps(dict(R=R,H=H0,stride=stride,scope='actual stationary score-defect residual optimization only on other old approved static root; population nominal',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 6)
