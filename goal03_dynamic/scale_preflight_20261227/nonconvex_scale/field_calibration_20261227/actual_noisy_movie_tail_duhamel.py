"""Actual reverse defect priced by bounded forward error and real camera gradient tail.
No new acquisitions. Same exact noisy OU trial, same fixed .004 interval."""
from actual_movie_noisy_ou_score_defect import *
from static_drift_moment_diagnostic import NOISE
from numpy.polynomial.legendre import leggauss
q,w=leggauss(16);tt=T*(q+1)/2;ww=w*T/2
def f_bound(a,cam):
    # observation functions nominal center c0, analytic bound on observable and conditional OU smoothing by contraction
    cen=2*D/a+2*NVAR;k=abs(CLOSURE[cam]);rad=np.array([rm(2,QG)+c for c in cen]);cl=np.prod([rm(int(i),QG)for i in k]);return np.r_[rad,cl]
def batch(G,X,P,act,j,cam):
    ids=[G.idx[p]for p in CAM[cam]];a=G.K[ids]+G.m[0];x=to_real(X[:,ids]/S);b=to_real((P+act)[:,ids]/S);jt=to_real(j[:,ids]/S);db=b+x*np.repeat(a,2)
    # outer reverse time nodes b; inner actual forward error time h=t-b
    rc=[];grad=[];inner=[];sup=[]
    for z in tt:
        f,g,lap,s=ou_pack(x,z,a,cam)
        r=-np.einsum('nfi,ni->nf',g,db);ja=np.einsum('nfi,ni->nf',g,jt);rc.append((r+2*ja)**2)
        grad.append(np.sum((g/np.repeat(np.sqrt(2)*S,2))**2,2));sup.append(s)
        v=[]
        for t in (T-z)*(q+1)/2:
            gg=ou_pack(x,t,a,cam)[1];v.append(np.einsum('nfi,ni->nf',gg,db)**2)
        inner.append(np.stack(v))
    return np.stack(rc),np.stack(grad),np.stack(inner),np.stack(sup),f_bound(a,cam)
def audit(dat,score,opt):
    rc,grad,inner,sup,fb=dat;C=np.sqrt(rc.mean(1));R=np.sqrt(inner.mean(2))
    # L² forward error via true stationary forward contraction.
    E2=np.einsum('k,tkf,t->tf',w,R,(T-tt)/2)
    n=len(tt);res=[]
    for i in range(3):
        j=3;prices=[]
        for f,c in ((i,j),(j,i)):
            e2=E2[:,f];cinf=2*fb[f];g2=grad[:,:,c]
            # For actual bounded forward error e, E|e|²|∇v|² ≤ κ²||e||² + ||e||∞² E[(|∇v|²−κ²)_+].
            # Optimize κ over deterministic grid fractions of certified derivative sup.
            caps=[]
            for frac in np.linspace(0,1,81):
                kap=sup[:,c]*frac
                tail=np.maximum(g2-kap[:,None]**2,0).mean(1)
                caps.append(kap**2*e2**2+cinf**2*tail)
            cap=np.sqrt(np.maximum(0,np.min(caps,0)))
            scalar=float(np.dot(ww,e2*C[:,c]));old=float(2*score*np.dot(ww,e2*sup[:,c]));tail=float(2*score*np.dot(ww,cap));prices.append((scalar,old,tail))
        err=sum(z[0]+z[2]for z in prices);raw=sum(z[0]+z[1]for z in prices)
        p=opt['point'][i];cur=opt['current_error'][i];se=opt['chain_SE'][i]
        res.append(dict(point=p,SE=se,current_error=cur,tail_propagation=err,plain_duhamel=raw,prior=opt['propagation'][i],nominal=bool(abs(p)>cur+err),minus2SE=bool(abs(p)>cur+err+2*se),prices=prices))
    return res

def main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];prev=json.loads((HERE/f'R{R}_actual_noisy_movie_optimized_gauge.json').read_text())['roots'];out=[]
    for k,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[k]['beta']);sc=[];rows0=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;dr=P+(G.K+G.m[0])*y
            fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
            j=F0-np.einsum('k,nki->ni',d,grad);h=j-act;qd=fd-np.einsum('k,nki->ni',d,Q);r=qd+dual_S(G,y,h,pre)+np.einsum('k,nki->ni',d[-3:],skew_parts(obj,y,dr,h))
            rows0.append([batch(G,x,P,act,j,cam)for cam in CAM]);sc.append(np.sum(abs(r)**2,1))
        score=float(np.sqrt(np.concatenate(sc).mean()));res=[]
        for c in range(2):
            arr=[np.concatenate([q[c][i]for q in rows0],axis=(2 if i==2 else 1))if i<3 else rows0[0][c][i]for i in range(5)]
            opt={key:np.array(prev[k][key])[c]for key in ('point','current_error','chain_SE','propagation')};res.append(audit(arr,score,opt))
        print(R,k,'B',res[1],flush=True);out.append(dict(root=seed,sha=rec['sha256'],score=score,results=res))
    (HERE/f'R{R}_actual_noisy_movie_tail_duhamel.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='actual noisy bounded witness exact forward error tail split; static plug-in nominal only',roots=out),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
