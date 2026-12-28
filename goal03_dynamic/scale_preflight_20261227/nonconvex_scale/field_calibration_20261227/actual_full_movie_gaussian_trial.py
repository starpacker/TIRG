"""Whole five-frame noisy Gaussian OU trial with exact jumps, real drift/score-defect pricing.
Observation-space Sobol points are mathematical quadrature of known OU reference, NOT physical movies.
Actual data are only old approved unordered static snapshots; no new acquisitions."""
from actual_noisy_movie_joint_refined import *
from scipy.stats import qmc
from scipy.special import ndtri
from numpy.polynomial.legendre import leggauss
NFRAME=5;GAP=.004;T0=GAP*4
qx,qw=leggauss(16);s0=GAP*(qx+1)/2;w0=GAP*qw/2
NVAR=np.array([NOISE[k]for k in (9,18,45)])/(2*S*S)
DV=np.repeat(D,2);NV=np.repeat(NVAR,2);SC=np.repeat(np.sqrt(2)*S,2)

def fac(y):return np.ones(len(y)),np.broadcast_to(1/NV,y.shape),y.copy()
def mul(g,h):
    c,A,m=g;d,B,n=h;Q=A+B;v=(A*m+B*n)/Q
    z=c*d*np.exp(-.5*np.sum(A*B/Q*(m-n)**2,axis=-1))
    return z,Q,v
def prop(g,t,a):
    c,A,m=g;E=np.exp(-a*t);V=DV/a*(-np.expm1(-2*a*t));den=1+A*V
    return c*np.prod(den**-.5,axis=-1),A*E*E/den,m/E
def evalg(g,x):
    c,A,m=g;z=x[None]-m[:,None];v=c[:,None]*np.exp(-.5*np.sum(A[:,None]*z*z,-1));gr=-A[:,None]*z*v[:,:,None]
    # exact global physical gradient norm max for diagonal Gaussian factor
    sup=c*np.sqrt(np.max(A/(SC*SC),axis=-1)/np.e)
    return v,gr,sup
def sequences(y,a):
    # index j is chronological gap between y_j and y_{j+1}.
    M=[fac(y[:,j])for j in range(5)]
    U=[None]*4;V=[None]*4;g=M[-1]
    for j in range(3,-1,-1):
        U[j]=g;g=mul(M[j],prop(g,GAP,a))
    end=g;g=M[0]
    for j in range(4):
        V[j]=g;g=mul(M[j+1],prop(g,GAP,a))
    return U,V,end,g
def math_nodes(a,n,seed):
    # independent real coordinate OU stationary Gaussian reference; actual detector noise.
    a=np.asarray(a);k=np.arange(5);cov=np.stack([DV[i]/a[i]*np.exp(-a[i]*abs(k[:,None]-k[None])*GAP)+NV[i]*np.eye(5)for i in range(6)])
    u=qmc.Sobol(30,scramble=True,seed=seed).random_base2(int(np.log2(n)));z=ndtri(np.clip(u,1e-15,1-1e-15)).reshape(n,6,5)
    y=np.einsum('nij,nkj->nki',np.broadcast_to(np.eye(5),(0,5,5)),z) if False else np.einsum('fst,nft->nfs',np.linalg.cholesky(cov),z).transpose(0,2,1)
    logdet=np.linalg.slogdet(cov)[1].sum();logq=-.5*(30*np.log(2*np.pi)+logdet+(z*z).sum((1,2)))
    # normalization from likelihood-factor scaling to actual density is (2πNV)^(-5/2) per coordinate.
    logpeak=-2.5*np.log(2*np.pi*NV).sum()
    return y,logq,logpeak

def check():
    # Gaussian-chain exact likelihood integral against stationary reference matches full covariance.
    a=np.repeat([12.,21.,48.],2);y,logq,logpeak=math_nodes(a,8,999)
    U,V,g,r=sequences(y,a)
    def ave(g):
        c,A,m=g;den=1+A*DV/a;return c*np.prod(den**-.5,axis=1)*np.exp(-.5*np.sum(A*m*m/den,1))
    p=ave(g)
    assert np.max(abs(np.log(p)+logpeak-logq))<1e-10
    pr=ave(r);assert np.max(abs(np.log(pr)+logpeak-logq))<1e-10
    print('Gaussian 5-frame likelihood check',float(np.max(abs(np.log(p)+logpeak-logq))),flush=True)

def movie_eval(y,a,x,db,jt,score,reverse=False):
    if reverse:y=y[:,::-1]
    U,V,end,rev=sequences(y,a);n=len(y);nt=4*len(s0)
    p=evalg(end,x)[0].mean(1);p0=p.copy();corr=np.zeros(n)
    r2=[];c2=[];b2=[];bc=[];en=[];sup=[];ss=[];w=[];Fgrad=[];Fsup=[]
    # primal time increases from y4 toward y0
    for j in range(3,-1,-1):
        for s,wt in zip(s0,w0):
            u,gu,us=evalg(prop(U[j],s,a),x);v,gv,vs=evalg(prop(V[j],GAP-s,a),x)
            ru=-np.einsum('nki,ki->nk',gu,db);rv0=-np.einsum('nki,ki->nk',gv,db)
            ja=np.einsum('nki,ki->nk',gv,jt);rc=rv0+2*ja
            # r_old= L0v+Lv = 2L0v-rv0. L0 v analytic
            c,A,m=prop(V[j],GAP-s,a);zz=x[None]-m[:,None];lap=v*np.sum(DV[None,None,:]*(A[:,None]**2*zz*zz-A[:,None]),2);L0=lap-np.einsum('nki,ki->nk',gv,x*a)
            av=2*L0-rv0
            corr+=wt*np.mean(v*ru,1)
            eg=np.sum((gv/SC)**2,2);r2.append(np.mean(ru*ru,1));c2.append(np.mean(rc*rc,1));b2.append(np.mean(av*av,1));bc.append(np.mean(av*rc,1));en.append(np.mean(eg,1));sup.append(vs);ss.append((3-j)*GAP+s);w.append(wt);Fgrad.append(eg);Fsup.append(us)
    p-=corr
    r2,c2,b2,bc,en,sup,ss,w,Fgrad,Fsup=map(np.asarray,(r2,c2,b2,bc,en,sup,ss,w,Fgrad,Fsup))
    e0=[];e1=[]
    for mul0 in (.25,.5,1.,2.,4.):
        lam=mul0/T0;fr=np.sqrt(np.einsum('t,tn->n',w*np.exp(2*lam*(T0-ss)),r2/lam));old=np.sqrt(b2/lam)+2*np.sqrt(en);sc=np.sqrt(c2/lam)+2*score*sup/np.sqrt(lam)
        mix=[]
        for q0 in np.linspace(0,1,9):
            rn=np.sqrt(np.maximum(0,(q0*q0*c2+(1-q0)**2*b2+2*q0*(1-q0)*bc)/lam));mix.append(rn+2*(1-q0)*np.sqrt(en)+2*q0*score*sup/np.sqrt(lam))
        new=np.min(mix,0);e0.append(fr*np.sqrt(np.einsum('t,tn->n',w*np.exp(-2*lam*(T0-ss)),old**2)));e1.append(fr*np.sqrt(np.einsum('t,tn->n',w*np.exp(-2*lam*(T0-ss)),new**2)))
    # Tail Duhamel price on exact positive likelihood trials. At actual same-time forward error e(s),
    # ||e||∞ <= 1 since both true and OU trial are in [0,1].
    # accumulated forward error at ss via positive quadrature (global smooth segment-wise interpolation).
    E2=[];rr=np.sqrt(r2)
    for k in range(nt):
        # approximate mathematical cumulative quadrature to node using a fixed monotone linear interpolation.
        # Strict time integration error not certified; this is a diagnostic only.
        prev_gap=k//len(s0);local=k%len(s0);before=np.sum(w[:prev_gap*len(s0),None]*rr[:prev_gap*len(s0)],0) if prev_gap else np.zeros(n)
        st=s0[:local+1];v0=rr[prev_gap*len(s0):k+1]
        ssx=np.r_[0,st];vv=np.concatenate([v0[:1],v0]);before+=np.trapezoid(vv,ssx,axis=0);E2.append(before)
    E2=np.asarray(E2)
    # actual dual score term weighted by e via gradient tail; optimize k=sup fraction.
    cap=[]
    for frac in np.linspace(0,1,17):
        k=sup*frac;tail=np.maximum(Fgrad-k[:,:,None]**2,0).mean(2);cap.append(k*k*E2*E2+tail)
    tail=np.sum(w[:,None]*(E2*np.sqrt(c2)+2*score*np.sqrt(np.min(cap,0))),0)
    return dict(trial=p,uncorrected=p0,correction=corr,old_error=np.min(e0,0),score_error=np.min(e1,0),tail_error=tail,best_error=np.minimum(np.min(e1,0),tail))
def main(R,cam,nnode=64,stride=4):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre);du=json.loads((HERE/f'R{R}_passive_full_field_dual_second.json').read_text())['roots'];refs=json.loads((HERE/f'R{R}_actual_score_reference_refinement.json').read_text())['roots'];out=[]
    ids=[G.idx[p]for p in CAM[cam]];a=np.repeat(G.K[ids]+G.m[0],2)
    # same mathematical points across actual static roots; not physical A/B movie sampling.
    y,logq,logpeak=math_nodes(a,nnode,202612290101+R);ref=np.exp(logq-logpeak)
    for held,seed in enumerate(SEEDS[R]):
        path=HERE/f'R{R}_static_drift_{seed}_snapshots.npz';rec=json.loads((HERE/f'R{R}_static_drift_{seed}_receipt.json').read_text());assert hashlib.sha256(path.read_bytes()).hexdigest()==rec['sha256'];data=np.load(path)['snapshots'];d=np.array(du[held]['beta']);sc=[];xc=[];dbc=[];jc=[]
        for c in range(N):
          X=data[1,::stride,c,:];Y=X.copy();Y[:,M.i0]-=mu
          for i in range(0,len(X),6):
            x=X[i:i+6];yy=Y[i:i+6];P,act=decompose(M,x,drift(M,x));P[:,M.i0]+=H0;j,h,r=refined_j(G,obj,yy,P,act,pre,d,refs[held]);sc.append(r)
            z=to_real(x[:,ids]/S);xc.append(z);dbc.append(to_real((P+act)[:,ids]/S)+z*a);jc.append(to_real(j[:,ids]/S))
        score=float(np.sqrt(np.concatenate(sc).mean()));x=np.concatenate(xc);db=np.concatenate(dbc);jt=np.concatenate(jc);rows=[]
        for i in range(0,nnode,8):
            z=y[i:i+8];rows.append([movie_eval(z,a,x,db,jt,score,reverse)for reverse in (False,True)])
        p,q=[{key:np.concatenate([v[j][key]for v in rows])for key in rows[0][j]}for j in range(2)]
        lower=q['trial']-q['best_error'];err=p['best_error']+q['best_error'];delta=abs(p['trial']-q['trial']);valid=lower>0
        # approximate ratio for importance integration using same known mathematical reference, only where positive lower.
        upper=np.full(nnode,np.nan);upper[valid]=(delta[valid]+err[valid])**2/(lower[valid]*ref[valid])
        # pointwise feasibility cannot be called a bound on complement or whole film.
        vals=dict(root=seed,sha=rec['sha256'],score=score,nodes=nnode,positive_denominator=int(valid.sum()),positive_both=int(((p['trial']-p['best_error']>0)&valid).sum()),median_rel_p_error=float(np.median(p['best_error']/np.maximum(p['trial'],1e-300))),median_rel_q_error=float(np.median(q['best_error']/np.maximum(q['trial'],1e-300))),median_rel_difference=float(np.median(delta/np.maximum(q['trial'],1e-300))),median_ratio_to_ref=float(np.median(q['trial']/ref)),conditional_valid_chi_price_sum=float(np.nansum(upper)/nnode),reference_logpeak=float(logpeak),p={k:v.tolist()for k,v in p.items()},q={k:v.tolist()for k,v in q.items()},math_reference_norm=ref.tolist(),valid=valid.tolist(),pointwise_chi_price=[float(v)if np.isfinite(v)else None for v in upper])
        print(R,cam,held,{k:v for k,v in vals.items()if k not in ('p','q','math_reference_norm','valid','pointwise_chi_price')},flush=True);out.append(vals)
    (HERE/f'R{R}_{cam}_actual_full_movie_gaussian_trial.json').write_text(json.dumps(dict(R=R,H=H0,cam=cam,scope='full 5-frame actual noisy movie likelihood trial, fixed mathematical reference quadrature not physical acquisition; static finite population and time integration nominal, no total KL upper',roots=out),indent=2)+'\n')
if __name__=='__main__':check();main(int(sys.argv[1]),sys.argv[2],int(sys.argv[3])if len(sys.argv)>3 else 64)
