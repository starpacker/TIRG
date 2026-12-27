"""True passive global dual Poisson corrections with known Gibbs generator.
Deterministic QMC quadrature; no trajectory acquisition."""
from passive_split_poisson_qmc import *
from static_active_triad_hodge import setup,get
def dualdata(M,X):
    pre=setup(M);ip,iq,il,coeff,starts,_=pre;N=M.N
    # 7 symmetric cubic candidates plus exact uniform field primitive.
    lapc=np.zeros(len(coeff))
    for i in range(N):
        q=np.flatnonzero((ip==i)&(iq==i)&(il==M.i0))
        assert len(q)==1;lapc+=2*coeff[:,q[0]]
    out=[]
    for j in range(0,len(X),4):
        Y=X[j:j+4];base=drift(M,Y);P,active=decompose(M,Y,base);a,G=get(M,Y,pre)
        grad=G[:,:len(coeff)+1] # cubic + zero-mode constant gradient
        phi=np.concatenate([np.einsum('nki,ni->nk',grad[:,:len(coeff)],Y.conj()).real/3,Y[:,M.i0].real[:,None]],axis=1)
        lap=np.c_[Y[:,M.i0].real[:,None]*lapc[None,:],np.zeros(len(Y))]
        LP=np.einsum('nki,ni->nk',grad,P.conj()).real+lap
        field=np.zeros_like(active);field[:,M.i0]=PARAM[M.R][1];vt=active+field
        Vg=np.einsum('nki,ni->nk',grad,active.conj()).real;Vt=np.einsum('nki,ni->nk',grad,vt.conj()).real
        Fg=-np.einsum('ni,ni->n',active,P.conj()).real;Ft=-np.einsum('ni,ni->n',vt,P.conj()).real
        gram=np.einsum('nki,nli->nkl',grad,grad.conj()).real
        prod=[];prodL=[]
        for a,b in itertools.combinations_with_replacement(range(phi.shape[1]),2):
            prod.append(phi[:,a]*phi[:,b]);prodL.append(phi[:,a]*LP[:,b]+phi[:,b]*LP[:,a]+2*gram[:,a,b])
        out.append([phi,LP,Vg,Vt,Fg,Ft,np.stack(prod,1),np.stack(prodL,1)])
    return [np.concatenate([v[i]for v in out])for i in range(8)]
def fit_dual(data,w,H0):
    phi,LP,Vg,Vt,Fg,Ft,P,PL=data
    cg=ls(LP,Fg,w);ct=cg.copy();ct[-1]-=H0 # exact field χH=-H φ0
    chi=phi@ct;target=Ft*chi-Vt@ct
    cz=ls(PL,target,w)
    return cg,ct,cz
def audit_dual(data,w,par,primal,spl,tri):
    phi,LP,Vg,Vt,Fg,Ft,P,PL=data;cg,ct,cz=par;chi_g=phi@cg;chi=phi@ct;zt=P@cz
    Rc=Fg-LP@cg;Rt=Ft-LP@ct;Rz=Ft*chi-Vt@ct-PL@cz
    pp,aa,Lp,Lt,P1,T1,H0,H1=primal;b,cg0,ch,bc=spl
    mul=lambda A,b:np.einsum('cnki,cki->cnk',A,b)
    R0=pp-mul(Lp,b);rg=aa-mul(Lt-Lp-H0,b);rh=-mul(H0,b);r1=rg+rh-mul(P1,cg0+ch)
    K=-mul(T1-P1,cg0+ch)
    B0=rg-mul(P1,cg0)
    B1=B0-chi_g[None,:,None]*R0
    A1=K-chi[None,:,None]*r1+zt[None,:,None]*R0
    # Any passive LP control zero mean; also use first previous tensor controls if available. 
    mean=lambda x:np.einsum('n,cnk->ck',w,x)
    norm=lambda x:np.sqrt(np.einsum('n,cnk->ck',w,x*x))
    F=lambda x:float(np.sqrt(w@(x*x)))
    gamma=(tri[0]+np.sqrt(tri[0]**2+4*tri[1]/3))/2
    gap=gamma*np.exp(-1.5*(gamma-tri[0])**2/tri[1])
    return dict(gap=float(gap),dual_rms=[F(Rc),F(Rt),F(Rz)],R0_rms=norm(R0).tolist(),R1_rms=norm(r1).tolist(),B_raw=mean(B0).tolist(),B_corrected=mean(B1).tolist(),B_nominal_error=(F(Rc)/gap*norm(R0)).tolist(),A_raw=mean(K).tolist(),A_corrected=mean(A1).tolist())
def main(R):
    M=FieldStrang(R,PARAM[R][0],0.,H).model
    prim=[];dual=[];weights=[]
    for root in ROOTS:
        X,lw,m=proposal(M,9,root);w=np.exp(lw-logsumexp(lw));prim.append(gather(M,X,None));dual.append(dualdata(M,X));weights.append(w)
    out=[]
    for held in range(2):
        tr=1-held;pd=fit_split(prim[tr],weights[tr]);dd=fit_dual(dual[tr],weights[tr],PARAM[R][1]);r=audit_dual(dual[held],weights[held],dd,prim[held],pd,(PARAM[R][0],R/3))
        out.append(dict(held=held,result=r,chi_g=dd[0].tolist(),chi_total=dd[1].tolist(),zeta=dd[2].tolist()))
        print(R,held,'gap',r['gap'],'dual RMS',r['dual_rms'],'B corrected',np.array(r['B_corrected'])[1,[2,4,5]].tolist(),'B bound',np.array(r['B_nominal_error'])[1,[2,4,5]].tolist(),'A corrected',np.array(r['A_corrected'])[0,[2,4,5]].tolist(),flush=True)
    (HERE/f'R{R}_passive_global_dual_qmc.json').write_text(json.dumps(dict(R=R,scope='actual nonperturbative passive Gibbs density integration; trial dual product correction, nominal residual terms not strict integral bounds; no physical data',roots=out),indent=2)+'\n')
if __name__=='__main__':
    import itertools
    for R in PARAM:main(R)
