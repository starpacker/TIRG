"""Spectrally resolved nonlinear passive Poisson trial. Existing unordered snapshots only."""
from static_neutral_skew_passive_poisson import *

def shell_parts(M,X,B,P,cam):
    ps=CAM[cam];ids=[M.idx[p]for p in ps];rates=M.K[ids]+M.m[0]
    z=X[:,ids]/S;x=to_real(z);b=to_real(B[:,ids]/S);p=to_real(P[:,ids]/S)
    # Linear mass mismatch and nested cubic convolution decomposition with all camera modes retained.
    cuts=sorted(set([45,min(90,int(M.K.max())),int(M.K.max())]))
    assert cuts[0]>=max(M.K[ids])
    a=float(M.m[0]-M.rs[0])
    dr=to_real(a*z);lp=to_real(a*P[:,ids]/S);lt=to_real(a*B[:,ids]/S)
    J=np.broadcast_to(a*np.eye(6),(len(X),6,6)).copy()
    parts=[(dr,lp,lt,J)]
    last=None
    for cut in cuts:
        mask=M.K<=cut;N_s=int(mask.sum())
        F,FP,FB=M.field(np.stack([X*mask,P*mask,B*mask]))
        C,CP,CB=M.modes(np.stack([F**3,F*F*FP,F*F*FB]))
        dr=to_real(-M.u/6*C[:,ids]/S)
        lap=-M.u*N_s*X[:,ids]
        lp=to_real((-M.u/2*CP[:,ids]+lap)/S)
        lt=to_real((-M.u/2*CB[:,ids]+lap)/S)
        sq=fftn(F*F,axes=(-3,-2,-1))/M.P**3
        J=np.zeros((len(X),6,6))
        for j,q in enumerate(ps):
            diff1=(np.array(ps)-np.array(q))%M.P;diff2=(np.array(ps)+np.array(q))%M.P
            a1=-M.u/2*sq[:,diff1[:,0],diff1[:,1],diff1[:,2]];a2=-M.u/2*sq[:,diff2[:,0],diff2[:,1],diff2[:,2]]
            J[:,:,2*j]=to_real((a1+a2)*(S[j]/S))
            J[:,:,2*j+1]=to_real(1j*(a1-a2)*(S[j]/S))
        cur=(dr,lp,lt,J)
        parts.append(cur if last is None else tuple(x-y for x,y in zip(cur,last)))
        last=cur
    # Check true passive delta drift and full derivative decomposition.
    D0=P[:,ids]/S+z*rates
    assert np.allclose(sum(v[0]for v in parts),to_real(D0),atol=1e-9)
    return x,b,p,parts,cuts

def eval_shell(M,X,B,cam):
    P,A=decompose(M,X,B);x,b,p,parts,cuts=shell_parts(M,X,B,P,cam)
    rates=tuple(float(M.K[M.idx[q]]+M.m[0])for q in CAM[cam])
    orig=evaluate(M,X,B,cam);rp=evaluate(M,X,P,cam)
    rows=[]
    for k,fun in enumerate(basis(cam,rates)):
        y=np.stack([np.broadcast_to(v,(len(x),))for v in fun(*x.T)],axis=1)
        C=y[:,:6];Jc=y[:,6:42].reshape(len(x),6,6);lap=y[:,42:]
        LCp=np.einsum('nij,nj->ni',Jc,p)+lap
        LCt=np.einsum('nij,nj->ni',Jc,b)+lap
        rs=[];qp=[];qt=[]
        for dr,Lp,Lt,J in parts:
            cross=2*np.einsum('nij,nij,j->ni',Jc,J,np.repeat(D,2))
            rs.append((C*dr).reshape(len(x),3,2).sum(2))
            qp.append((LCp*dr+C*Lp+cross).reshape(len(x),3,2).sum(2))
            qt.append((LCt*dr+C*Lt+cross).reshape(len(x),3,2).sum(2))
        rows.append([np.concatenate(v,axis=1)for v in (rs,qp,qt)])
    ra,pa,ta=[np.stack([v[j]for v in rows],axis=1)for j in range(3)]
    assert np.allclose(ra.sum(-1),rp[...,1],atol=1e-8)
    return np.concatenate([orig,rp[...,1:2],orig[...,1:2]-rp[...,1:2],ra,pa,ta],axis=2),cuts
def check_shell():
    M=FieldStrang(3,*PARAM[3],H).model;v=np.arange(M.N)-M.i0;X=(.002*np.cos(v)+.002j*np.sin(v))[None,:];B=drift(M,X);P,_=decompose(M,X,B)
    for cam in CAM:
        a,c=eval_shell(M,X,B,cam);b=evaluate_passive(M,X,B,cam);n=(a.shape[-1]-7)//3
        assert np.max(abs(a[:,:,:7]-b[:,:,:7]))<1e-9
        for j in range(3):
            assert np.max(abs(a[...,7+j*n:7+(j+1)*n].reshape(len(X),len(PAIRS),-1,3).sum(2)-b[...,7+3*j:10+3*j]))<1e-8
    print('shell generator sum matches independently verified full operator to 1e-8',flush=True)
def fit_shell(train):
    n=(train.shape[-1]-7)//3
    V=train.transpose(0,2,1,3,4).reshape(-1,2,len(PAIRS),train.shape[-1])
    pp=V[...,5];Z=V[...,7+n:7+2*n];bet=np.zeros((2,len(PAIRS),n))
    for i in range(2):
      for k in range(len(PAIRS)):
        m=Z[:,i,k];s=np.maximum(np.sqrt(np.mean(m*m,axis=0)),1e-20);zz=m/s
        # fixed tiny ridge for numerical rank; no direction signal used.
        bet[i,k]=np.linalg.solve(zz.T@zz+1e-5*len(zz)*np.eye(n),zz.T@pp[:,i,k])/s
    return bet
def audit_shell(V,beta):
    n=(V.shape[-1]-7)//3;pp=V[...,5];aa=V[...,6]
    Zp=V[...,7+n:7+2*n];Zt=V[...,7+2*n:];bc=beta[None,:,None,:,:]
    pv=pp-np.sum(Zp*bc,axis=-1);av=aa-np.sum((Zt-Zp)*bc,axis=-1);tot=pv+av
    assert np.allclose(tot,V[...,1]-np.sum(Zt*bc,axis=-1),atol=1e-8,rtol=1e-8)
    norm=np.sqrt(V[...,3].mean((0,2))*V[...,4].mean((0,2)))
    vals=np.stack([V[...,0],pp,aa,pv,av,tot],axis=-1);m=vals.mean(2)
    point=m.mean(0)/norm[...,None];se=m.std(0,ddof=1)/2/norm[...,None];rms=np.sqrt((vals**2).mean((0,2)))/norm[...,None]
    var=np.var(vals,axis=2,ddof=1).mean(0)/(norm[...,None]**2)
    return dict(point=point.tolist(),chain_SE=se.tolist(),rms=rms.tolist(),variance=var.tolist(),held_chain_means=m.tolist(),norm=norm.tolist())
def main(R):
    M=FieldStrang(R,*PARAM[R],H).model;roots=[];pins=[]
    for seed in SEEDS[R]:
      p=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256'];pins.append(rec['sha256']);snap=np.load(p)['snapshots'];lev=[]
      for l in range(2):
        ch=[]
        for c in range(N):
            X=snap[l,:,c,:];o=[]
            for j in range(0,len(X),8):
                Y=X[j:j+8];B=drift(M,Y);oo=[eval_shell(M,Y,B,cam)for cam in CAM];cuts=oo[0][1];o.append([q[0]for q in oo])
            ch.append(np.concatenate(o,axis=1))
        lev.append(ch)
      roots.append(lev)
    Q=np.array(roots);out=[]
    for train in range(2):
        beta=fit_shell(Q[train,1]);vals=[audit_shell(Q[1-train,lev],beta)for lev in range(2)]
        out.append(dict(train=train,beta=beta.tolist(),coarse_fine=vals))
        f=vals[1];p=np.array(f['point']);r=np.array(f['rms'])
        print(R,train,cuts,'A/B closure P/A,total point',np.round(p[:,[2,4,5],3:],5).tolist(),'passive rms/active rms',np.round(r[:,[2,4,5],3]/r[:,[2,4,5],4],3).tolist(),'passive rms reduction',np.round(r[:,[2,4,5],1]/r[:,[2,4,5],3],3).tolist(),flush=True)
    (HERE/f'R{R}_static_neutral_skew_shell_poisson.json').write_text(json.dumps(dict(R=R,scope='old unordered static snapshot; independent passive-residual-only fit; true passive/total L of shell terms; no new acquisition',raw_sha256=pins,cuts=cuts,columns=['raw','passive1','active1','passive2','active2','total2'],results=out),indent=2)+'\n')
if __name__=='__main__':
    check_shell()
    for R in PARAM:main(R)
