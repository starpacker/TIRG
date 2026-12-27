"""Actual finite-activity camera A reflection zero-H passive score defect.
Exact stationarity energy/Dirichlet/Hellinger structure; old static plug-in only."""
from actual_full_field_bidual_product import *
def bank0(G,obj,X,P0,V,pre):
    dr=P0+(G.K+G.m[0])*X;fd,Q,grad=obj.bank(X,dr,P0,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*X[:,iq]*X[:,il],starts,axis=1);F0[:,G.i0]-=mean
    DP=np.concatenate([(F0-fd)[:,None],Q[:,-3:]-grad[:,-3:]],1)
    return np.concatenate([V[:,None],DP],1)
def run(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];G=copy.copy(M);G.m=np.array(M.m,copy=True);pre=dual_setup(G);obj=DualSecond(G,0.,0.,pre)
    lam=json.loads((HERE/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['numeric']['gap']
    allroots=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];cc=[]
        for c in range(N):
            X=data[1,::4,c,:];rr=[]
            for i in range(0,len(X),6):
                x=X[i:i+6];P0,act=decompose(M,x,drift(M,x));V=act.copy();V[:,M.i0]+=H0;b=P0+V
                Z=bank0(G,obj,x,P0,V,pre);C=(Z@Z.conj().transpose(0,2,1)).real;rr.append(C)
            cc.append(np.concatenate(rr).mean(0))
        allroots.append((np.stack(cc),rec['sha256']))
    out=[]
    for k,(C,sha) in enumerate(allroots):
        train=allroots[1-k][0].mean(0);beta=fit(train);e=np.r_[1.,-beta];base=np.sqrt(C[:,0,0]);new=np.sqrt(np.maximum(0,np.einsum('i,nij,j->n',e,C,e)))
        r=float(np.sqrt(np.mean(new**2)));raw=float(np.sqrt(np.mean(base**2)))
        out.append(dict(held=k,sha=sha,beta=beta.tolist(),raw_V_norm=raw,score_defect_upper_nominal=r,TV_reflection_upper_nominal=min(1.,r/np.sqrt(lam)),four_gap_path_time_upper_nominal=4*H*r*r,chain_norm=new.tolist()))
        print(R,k,out[-1],flush=True)
    (HERE/f'R{R}_actual_zero_field_score_reflection_audit.json').write_text(json.dumps(dict(R=R,H=H0,scope='formal actual score relative to zero-H passive reference, exact weighted Hodge norm upper; moments old static plug-in not certified; not A movie KL upper',passive_gap=lam,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in (3,4,5):run(R)
