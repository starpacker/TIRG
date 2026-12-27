"""Second true-passive weighted Hodge gauge with full H, no physical data."""
from passive_finite_field_flux import *
from static_second_hodge_normal_form import primal_gauge_differential,realfull
from scipy.fft import fftn

def coord(G,cam):
    Q=np.zeros((6,G.N))
    for i,p in enumerate(CAM[cam]):
        j=G.idx[p]-G.i0
        Q[2*i,2*abs(j)-1]=1;Q[2*i+1,2*abs(j)]=np.sign(j)
    return Q

def rows(G,Y,cam,mu):
    Q=coord(G,cam);ids=[G.idx[p]for p in CAM[cam]];a=G.K+G.m[0];V=-a*Y
    n=len(Y);u=G.u;m=G.m[0];r=float(G.rs[0]);ix=np.arange(G.i0+1,G.N);im=G.N-1-ix
    def low(v):return np.sqrt(2)*to_real(v[:,ids])
    def cv(C):
        o=np.zeros((len(C),G.N),complex);o[:,0]=C[:,G.i0];o[:,1::2]=(C[:,ix]+C[:,im])/np.sqrt(2);o[:,2::2]=1j*(C[:,ix]-C[:,im])/np.sqrt(2);return o
    def row_coeff(p,coef):
        q=cv(coef);return (np.sqrt(2)*q.real,np.sqrt(2)*q.imag)
    k=m-r-u*mu**2/2
    out=[(k*low(Y),k*low(V),np.broadcast_to(k*Q,(n,*Q.shape)))]
    last=[None,None]
    for cut in sorted(set([45,min(90,int(G.K.max())),int(G.K.max())])):
        mask=G.K<=cut;N=int(mask.sum());ys=Y*mask
        F,FV=G.field(np.stack([ys,V*mask]))
        sq,cb,sqv,cbv=G.modes(np.stack([F*F,F**3,F*FV,F*F*FV]))
        drift=[low(-u*mu/2*sq),low(-u/6*cb)]
        lv=[low(-u*mu*sqv),low(-u/2*cbv-u*N*ys)]
        sf=fftn(F*F,axes=(-3,-2,-1))/G.P**3
        js=[[],[]]
        for p in CAM[cam]:
            diff=np.array(p)-G.keys;ii=np.array([G.idx.get(tuple(v),-1)for v in diff]);ok=ii>=0;c=np.zeros_like(Y);c[:,ok]=ys[:,ii[ok]];mm=diff%G.P
            js[0].extend(row_coeff(p,-u*mu*c*mask));js[1].extend(row_coeff(p,-u/2*sf[:,mm[:,0],mm[:,1],mm[:,2]]*mask))
        for j in range(2):
            cur=(drift[j],lv[j],np.stack(js[j],1))
            out.append(cur if last[j] is None else tuple(x-y for x,y in zip(cur,last[j])))
            last[j]=cur
    # Active-only Jacobian rows and columns; independent of zero shift.
    jr=[];jc=[]
    for p in CAM[cam]:
        p=np.array(p);diff=p-G.keys;ii=np.array([G.idx.get(tuple(v),-1)for v in diff]);ok=ii>=0;c=np.zeros_like(Y);c[:,ok]=Y[:,ii[ok]]
        jr.extend(row_coeff(p,-18*G.g*np.sum(G.keys*diff,1)*c))
        cols=[]
        for sign in (1,-1):
            q=sign*p;df=G.keys-q;ii=np.array([G.idx.get(tuple(v),-1)for v in df]);ok=ii>=0;c=np.zeros_like(Y);c[:,ok]=Y[:,ii[ok]]
            cols.append(-18*G.g*(df@q)*c)
        jc.extend([realfull(G,(cols[0]+cols[1])/np.sqrt(2)),realfull(G,1j*(cols[0]-cols[1])/np.sqrt(2))])
    jr=np.stack(jr,1);jc=np.stack(jc,1)
    return Q,out,jr,jc-jr

def calc(G,Y,P,cam,mu,j):
    n=len(Y);ids=[G.idx[p]for p in CAM[cam]];rates=tuple(float(G.K[i]+G.m[0])for i in ids);al=np.repeat(rates,2)
    x=np.sqrt(2)*to_real(Y[:,ids]);db=np.sqrt(2)*to_real(P[:,ids]+Y[:,ids]*np.array(rates));beta=realfull(G,P+(G.K+G.m[0])*Y)
    Q,cols,Jrow,curl=rows(G,Y,cam,mu)
    assert np.max(abs(sum(c[0]for c in cols)-db))<1e-7
    out=[]
    for fun,er in primal_gauge_differential(cam,rates):
        d=np.stack([np.broadcast_to(v,(n,))for v in fun(*x.T)],1);S0=d[:,:36].reshape(n,6,6);DS=d[:,36:252].reshape(n,6,6,6);LS=d[:,252:288].reshape(n,6,6);gs=d[:,288:].reshape(n,-1,6)
        W=-np.einsum('nij,nj->ni',S0,db);cur0=-np.einsum('nij,nij->n',S0,Jrow@Q.T)
        cand=[];cur=[]
        for dr,Ldr,J in cols:
            wi=-np.einsum('nij,nj->ni',S0,dr)
            JW=-np.einsum('nijk,nj,ka->nia',DS,dr,Q)-np.einsum('nij,nja->nia',S0,J)
            Lw=-np.einsum('nij,nj->ni',LS,dr)-np.einsum('nij,nj->ni',S0,Ldr)-2*np.einsum('nijk,njk->ni',DS,J@Q.T)
            Hinv=-Lw+al*wi
            Sbeta=np.einsum('nia,ni->na',JW,db)-np.einsum('nia,na,ib->nb',JW,beta,Q)
            cand.append(Hinv@Q+Sbeta);cur.append(-np.einsum('nia,nia->n',JW,curl))
        for k in range(gs.shape[1]):cand.append(gs[:,k]@Q);cur.append(np.zeros(n))
        V=np.stack([W@Q]+cand,1);C=V@V.transpose(0,2,1)
        out.append((C,np.stack([cur0]+cur,1),np.einsum('nki,ni->nk',V,j)))
    return tuple(np.stack([v[k]for v in out],1)for k in range(3))

def dual_trial(G,Y,P,pre,d):
    ip,iq,il,T,U,starts,oq,qs,mean,C=pre
    prod=Y[:,iq]*Y[:,il];F0=np.add.reduceat(T[None]*prod,starts,axis=1);F0[:,G.i0]-=mean
    Fd,Gd=dual_eval(G,Y,P,pre);j=F0-np.einsum('k,nki->ni',d,Gd);df=Fd-np.einsum('k,nki->ni',d,Gd)
    return realfull(G,j),np.sum(abs(df)**2,1)

def main(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G)
    panels=[]
    # This second trial shares the exact original frozen mathematical integration roots.
    for seed in ROOTS:
        X,Y,lw=proposal_shift(M,H0,m,mu,10,seed);w=np.exp(lw[:256]-logsumexp(lw[:256]));_,d=training(M,G,H0,X[:256],Y[:256],w,pre)
        panels.append((X,Y,lw,d))
    prs=[]
    for k,(X,Y,lw,_) in enumerate(panels):
        rows=[];d=panels[1-k][3];dn=[]
        for i in range(0,len(X),8):
            x=X[i:i+8];y=Y[i:i+8];P,_=decompose(M,x,drift(M,x));P[:,M.i0]+=H0
            j,dd=dual_trial(G,y,P,pre,d);dn.append(dd);rows.append([calc(G,y,P,cam,mu,j)for cam in CAM])
        v=[np.concatenate([np.stack([q[k]for q in rr],1)for rr in rows])for k in range(3)]
        prs.append((lw,v,np.concatenate(dn)))
        print(R,k,'evaluated',flush=True)
    allout=[]
    for k,(lw,(C,S,J),dn) in enumerate(prs):
        lt,(Ct,_,_),_=prs[1-k];wt=np.exp(lt[:256]-logsumexp(lt[:256]));train=np.einsum('n,ncpkl->cpkl',wt,Ct[:256])
        b=np.stack([[fit(v)for v in r]for r in train]);lev=[]
        for count in (256,512,1024):
            w=np.exp(lw[:count]-logsumexp(lw[:count]));cc=np.einsum('n,ncpkl->cpkl',w,C[:count]);cur=np.einsum('n,ncpk->cpk',w,S[:count]);jj=np.einsum('n,ncpk->cpk',w,J[:count])
            # q = W - sum b*candidates, curl = S0 + sum b*S1.
            co=cur[:,:,0]+np.einsum('cpk,cpk->cp',b,cur[:,:,1:])+jj[:,:,0]-np.einsum('cpk,cpk->cp',b,jj[:,:,1:])
            p=np.array([[rms(c,v)for c,v in zip(row,bb)]for row,bb in zip(cc,b)]);dual=np.sqrt(w@dn[:count]);error=p*dual
            lev.append(dict(nodes=count,co=co.tolist(),error=error.tolist(),primal=p.tolist(),dual=float(dual),raw=np.sqrt(cc[:,:,0,0]).tolist(),nominal_separate=(abs(co)>error).tolist()))
        print(R,k,lev[-1],flush=True);allout.append(dict(held=k,beta=b.tolist(),levels=lev))
    (HERE/f'R{R}_passive_finite_field_second_gauge.json').write_text(json.dumps(dict(R=R,H=H0,m=m,mu=mu,scope='full H passive weak g gradient plus two Hodge gauges; known-density QMC nominal, no physical data',roots=allout),indent=2)+'\n')
if __name__=='__main__':main(int(sys.argv[1]))
