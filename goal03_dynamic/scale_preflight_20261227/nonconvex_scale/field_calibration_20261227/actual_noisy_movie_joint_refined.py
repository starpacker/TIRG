"""Joint refined true score + bounded OU correction + integrated camera current gauge + tail Duhamel.
Actual R5 old approved unordered static only. No new acquisitions or target sign fitting."""
from actual_noisy_movie_residual_correction import *
from actual_noisy_movie_optimized_gauge import bank
from actual_noisy_movie_tail_duhamel import q as tq,w as tw,tt,ww,f_bound

def refined_j(G,obj,y,P,act,pre,d,ref):
    dr=P+(G.K+G.m[0])*y;fd,Q,grad=obj.bank(y,dr,P,pre);ip,iq,il,T0,U,starts,oq,qs,mean,C=pre;F0=np.add.reduceat(T0[None]*y[:,iq]*y[:,il],starts,axis=1);F0[:,G.i0]-=mean
    jo=F0-np.einsum('k,nki->ni',d,grad);h0=jo-act;e0=np.broadcast_to(obj.e0,y.shape);Hbank=np.stack([h0,F0-act,e0,y,y[:,G.i0,None]*e0,y*(G.K>45)],1);j=jo+np.einsum('k,nki->ni',np.array(ref['h_delta']),Hbank);h=j-act
    deltaP=np.concatenate([(F0-fd)[:,None],Q[:,-3:]-grad[:,-3:]],1);Sh=np.concatenate([dual_S(G,y,h,pre)[:,None],skew_parts(obj,y,dr,h)],1);r=j-np.einsum('k,nki->ni',np.array(ref['S_weights']),deltaP-Sh)
    return j,h,np.sum(abs(r)**2,1)

def tail_batch(G,x,P,act,j,cam,co,cr):
    ids=[G.idx[p]for p in CAM[cam]];a=G.K[ids]+G.m[0];alpha=np.r_[2*a,np.dot(abs(CLOSURE[cam]),a)];z=to_real(x[:,ids]/S);b=to_real((P+act)[:,ids]/S);db=b+z*np.repeat(a,2);jt=to_real(j[:,ids]/S)
    dat=full_basis(G,x,P+act,j,cam,False);F,L,J,gr,sup,_,_=dat
    def make(c):
        return F@c,L@c,J@c,np.einsum('nki,kf->nfi',gr,c),np.einsum('i,if->f',sup,abs(c))
    f,lf,jf,gf,sf=make(co);v,lv,jv,gv,sv=make(cr)
    fsup=np.r_[low_basis(z,a,cam)[4],1.]@abs(co)
    C=[];Gr=[];Sup=[];Inner=[];bound=[]
    for s in tt:
        k=-np.expm1(-s*alpha)/alpha;kp=np.exp(-s*alpha)
        u,g,lap,s0=ou_pack(z,s,a,cam)
        r=-np.einsum('nfi,ni->nf',g,db);a0=np.einsum('nfi,ni->nf',g,jt)
        # v correction on true reverse side.
        rc=r+2*a0+kp[None]*v-k[None]*lv+2*k[None]*jv
        G0=np.concatenate([g/np.repeat(np.sqrt(2)*S,2),np.zeros((len(x),4,2))],2)
        gg=G0+k[None,:,None]*gv
        C.append(rc**2);Gr.append(np.sum(gg**2,2));Sup.append(s0+k*sv)
        h=T-s;kh=-np.expm1(-h*alpha)/alpha;bound.append(2*f_bound(a,cam)+kh*fsup)
        z0=[]
        for t in h*(tq+1)/2:
            p=-np.expm1(-t*alpha)/alpha;pp=np.exp(-t*alpha);g0=ou_pack(z,t,a,cam)[1];r0=-np.einsum('nfi,ni->nf',g0,db)
            z0.append((r0+pp[None]*f-p[None]*lf)**2)
        Inner.append(np.stack(z0))
    return tuple(np.stack(v)for v in (C,Gr,Inner,Sup,bound))
def tail_audit(dat,score):
    rc,grad,inner,sup,fb=dat;C=np.sqrt(rc.mean(1));R=np.sqrt(inner.mean(2));E2=np.einsum('k,tkf,t->tf',tw,R,(T-tt)/2)
    res=[]
    for i in range(3):
        j=3;prices=[]
        for f,c in ((i,j),(j,i)):
            e2=E2[:,f];cinf=fb[:,f];g2=grad[:,:,c];caps=[]
            for frac in np.linspace(0,1,81):
                kap=sup[:,c]*frac;tail=np.maximum(g2-kap[:,None]**2,0).mean(1);caps.append(kap**2*e2**2+cinf**2*tail)
            cap=np.sqrt(np.maximum(0,np.min(caps,0)));scalar=float(np.dot(ww,e2*C[:,c]));old=float(2*score*np.dot(ww,e2*sup[:,c]));tail=float(2*score*np.dot(ww,cap));prices.append((scalar,old,tail))
        res.append(dict(prices=prices,tail=float(sum(z[0]+z[2]for z in prices)),sup=float(sum(z[0]+z[1]for z in prices))))
    return res

def data_main(R,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre)
    du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];refs=json.loads((HERE/f'R{R}_actual_score_reference_refinement.json').read_text())['roots'];prev=json.loads((HERE/f'R{R}_actual_movie_noisy_ou_score_defect.json').read_text())['roots'];panels=[]
    for held,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[held]['beta']);sc=[];rows0=[];ous=[];fields=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];y=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0
            j,h,r=refined_j(G,obj,y,P,act,pre,d,refs[held]);fields.append((x,y,P,act,j,h));sc.append(r)
            rows0.append([full_basis(G,x,P+act,j,cam,high=False)for cam in CAM]);ous.append([evaluate(M,G,y,x,P,act,j,cam,ts)for cam in CAM])
        arr=[[np.concatenate([q[c][i]for q in rows0])if i<4 else rows0[0][c][i]for i in range(7)]for c in range(2)]
        uo=[[np.concatenate([q[c][i]for q in ous],1)if i!=5 else ous[0][c][i]for i in range(8)]for c in range(2)]
        panels.append((arr,uo,float(np.sqrt(np.concatenate(sc).mean())),fields,rec['sha256']));print(R,held,'refined data',panels[-1][2],flush=True)
    # Different refined score references per held root were fitted on the other root.
    # Forward residual fit independent of reference and other actual root only.
    # Reverse correction on other root may use that root's own (different) score trial; it still defines a legal trial,
    # and held residual priced with held true refined reference.
    trials=[];gpanels=[];tailpanels=[]
    for held,(arr,uo,score,fields,sha) in enumerate(panels):
        tr,to,_,_,_=panels[1-held];coeffs=[];correct=[];orig=[]
        for c,cam in enumerate(CAM):
            a=G.K[[G.idx[p]for p in CAM[cam]]]+G.m[0];alpha=np.r_[2*a,np.dot(abs(CLOSURE[cam]),a)]
            cf=fit_corr(tr[c],to[c],alpha);cr=cf.copy();coeffs.append((cf,cr,alpha));correct.append((combine(arr[c],uo[c],cf,alpha),combine(arr[c],uo[c],cr,alpha)));orig.append((combine(arr[c],uo[c],np.zeros_like(cf),alpha),combine(arr[c],uo[c],np.zeros_like(cr),alpha)))
        trials.append((coeffs,correct,orig))
        # Compute actual fixed-gap current gauge bank for corrected and original trial.
        rows=[];trows=[]
        for (x,y,P,act,j,h) in fields:
            gcam=[];tcam=[]
            for c,cam in enumerate(CAM):
                dat=full_basis(G,x,P+act,j,cam,False);ou=evaluate(M,G,y,x,P,act,j,cam,ts);cf,cr,alpha=coeffs[c]
                # corrected and original forward trial. Only low bank, last 2 aggregate gradient slots exactly zero.
                pair=[]
                for c0 in (cf,np.zeros_like(cf)):
                    u,l,jt,dt,g,s=combine(dat,ou,c0,alpha);assert np.max(abs(g[:,:,:,6:]))<1e-12
                    qdat=(u,dt-l,jt,dt+l,np.sum(g*g,3),s,l,g[:,:,:,:6])
                    pair.append(bank(G,y,x,P,act,h,j,cam,qdat))
                gcam.append(pair)
                # corrected pair with same forward trial, and independent dual, and old exact OU.
                t0=tail_batch(G,x,P,act,j,cam,cf,cf);tcam.append([t0,t0,tail_batch(G,x,P,act,j,cam,np.zeros_like(cf),np.zeros_like(cr))])
            rows.append(gcam);trows.append(tcam)
        gpanels.append([[tuple(np.concatenate([r[c][variant][i]for r in rows])for i in range(3))for c in range(2)]for variant in range(2)])
        tailpanels.append([[tuple(np.concatenate([r[c][variant][i]for r in trows],axis=(2 if i==2 else 1))if i<3 else trows[0][c][variant][i]for i in range(5))for c in range(2)]for variant in range(3)])
        print(R,held,'current and tail evaluated',flush=True)
    crossC=[]
    for held in range(2):
        coeffs,_,_=trials[held];fields=panels[1-held][3];cs=[[],[]]
        for (x,y,P,act,j,h) in fields:
            for c,cam in enumerate(CAM):
                da=full_basis(G,x,P+act,j,cam,False);ou=evaluate(M,G,y,x,P,act,j,cam,ts);cf,_,alpha=coeffs[c]
                u,l,jt,dt,g,s=combine(da,ou,cf,alpha);qdat=(u,dt-l,jt,dt+l,np.sum(g*g,3),s,l,g[:,:,:,:6])
                cs[c].append(bank(G,y,x,P,act,h,j,cam,qdat)[0])
        crossC.append([np.concatenate(z).mean(0)for z in cs])
        print(R,held,'cross gauge frozen same forward trial',flush=True)
    out=[]
    for held,(arr,uo,score,fields,sha) in enumerate(panels):
        coeffs,correct,orig=trials[held];res=[]
        for c,cam in enumerate(CAM):
            rows=[]
            for variant in range(2):
                C,S,J=gpanels[held][variant][c]
                # Gauge trained on other actual root with its own trial; difference in frozen trials is okay:
                # arbitrary skew/gradient candidates legal; residual always recomputed on held.
                Ct=crossC[held][c] if variant==0 else gpanels[1-held][variant][c][0].mean(0);b=np.stack([fit(v)for v in Ct]);coef=np.c_[np.ones(3),-b]
                q2=np.maximum(0,np.einsum('pk,npkl,pl->np',coef,C,coef));curr=np.einsum('pk,npk->np',b,S[:,:,1:])+np.einsum('pk,npk->np',coef,J)
                curerr=score*np.sqrt(q2.mean(0));point=curr.mean(0);se=curr.reshape(N,-1,3).mean(1).std(0,ddof=1)/np.sqrt(N)
                paths=(0,)if variant==0 else (2,)
                for path in paths:
                    tail=tail_audit(tailpanels[held][path][c],score);prop=np.array([v['tail']for v in tail])
                    # Add exact explicit static correction for choosing separate reverse trial.
                    corr=np.zeros_like(curr)
                    if path==1:
                        U,L,J0,dt,g,s=correct[c][0];V,LV,JV,DV,GV,SV=correct[c][1];r=dt-L
                        corr=-np.einsum('t,tnp->np',ws,(V[::-1,:,:3]-U[::-1,:,:3])*r[:,:,3,None]-(V[::-1,:,3,None]-U[::-1,:,3,None])*r[:,:,:3])
                    p0=(curr+corr).mean(0);s0=(curr+corr).reshape(N,-1,3).mean(1).std(0,ddof=1)/np.sqrt(N)
                    den=4*np.sqrt(np.array(prev[held]['observed_fourth'][c][:3])*prev[held]['observed_fourth'][c][3]);total=curerr+prop
                    rows.append(dict(variant=['corrected_same','corrected_dual','exact_OU'][path],point=p0.tolist(),SE=s0.tolist(),current_error=curerr.tolist(),propagation=prop.tolist(),tail_details=tail,nominal=(abs(p0)>total).tolist(),nominal_KL_lower=(np.maximum(abs(p0)-total,0)**2/den).tolist(),minus2SE=(np.maximum(abs(p0)-total-2*s0,0)**2/den).tolist()))
            res.append(rows)
        print(R,held,'B',res[1],flush=True);out.append(dict(root=SEEDS[R][held],sha=sha,score=score,results=res))
    (HERE/f'R{R}_actual_noisy_movie_joint_refined.json').write_text(json.dumps(dict(R=R,H=H0,t=T,scope='joint finite activity reference, fixed noisy camera and old unordered static data only; nominal moments and quadrature',roots=out),indent=2)+'\n')
if __name__=='__main__':data_main(int(sys.argv[1]))
