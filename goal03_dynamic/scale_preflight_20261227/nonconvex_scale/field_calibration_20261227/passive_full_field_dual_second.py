"""Second weighted dual Hodge gauge: actual quartic passive Gibbs, full calibrated H.
High-high Fourier contraction analytic; no physical acquisitions."""
from passive_finite_field_second_gauge import *
from collections import namedtuple

class DualSecond:
    def __init__(self,G,mu,H0,pre):
        self.G=G;self.mu=mu;self.a=G.K+G.m[0];self.H0=H0
        ip,iq,il,T,U,starts,oq,qs,mean,C=pre
        self.ip,self.iq,self.il,self.starts=ip,iq,il,starts
        self.C=2*G.g*(G.K[ip]-G.K[iq])/(self.a[ip]+self.a[iq]+self.a[il])
        self.ol=np.argsort(il,kind='stable');l=il[self.ol];self.ls=np.r_[0,np.flatnonzero(np.diff(l))+1];assert len(self.ls)==G.N
        self.cs=np.sum(self.C[iq==G.i0]);self.csum=np.add.reduceat(self.C[self.ol],self.ls);assert np.max(abs(self.csum))<1e-9
        self.outsum=np.add.reduceat(self.C,starts)
        self.k=float(G.m[0]-G.rs[0]-G.u*mu**2/2);self.c2=-G.u*mu/2;self.c3=-G.u/6
        self.c0=float(H0-G.rs[0]*mu-G.u*mu**3/6)
        self.e0=np.zeros((1,G.N),complex);self.e0[:,G.i0]=1
    def S(self,Y,d):
        return np.add.reduceat((self.C[None]*d[:,self.iq]*Y[:,self.il]),self.starts,axis=1)
    def Aadj(self,d,w):
        return np.add.reduceat((self.C[None]*w[:,self.ip]*d[:,self.iq].conj())[:,self.ol],self.ls,axis=1)
    def quantities(self,Y,dr):
        G=self.G;V=-self.a*Y;e0=np.broadcast_to(self.e0,Y.shape);k,c2,c3,c0=self.k,self.c2,self.c3,self.c0
        F,FV,Gd=G.field(np.stack([Y,V,dr]))
        sq,cb,fp,f2p,fd,f2d=G.modes(np.stack([F**2,F**3,F*FV,F**2*FV,F*Gd,F**2*Gd]))
        d=[k*Y+c0*e0,c2*sq,c3*cb]
        Ld=[k*V,2*c2*(fp+G.N*e0),3*c3*f2p+6*c3*G.N*Y]
        Dd=[k*dr,2*c2*fd,3*c3*f2d]
        Dv=[k*V,2*c2*fp,3*c3*f2p] # b0=V
        De0=[k*e0,2*c2*Y,3*c3*sq]
        # sum real orthonormal directions S(e, Dd[e])
        trace=[k*self.outsum[None]*e0,2*c2*self.outsum[None]*Y,3*c3*self.outsum[None]*sq]
        assert np.max(abs(sum(d)-dr))<1e-8
        return d,Ld,Dd,Dv,De0,trace,F
    def compute(self,Y,dr):
        G=self.G;d,Ld,Dd,Dv,De0,trace,F=self.quantities(Y,dr);V=-self.a*Y
        Sdr=self.S(Y,dr);SV=self.S(Y,V)
        # Dd[S(Y,dr)] and Dd[S(Y,V)] for both nonlinear shells.
        sf,sfv=G.field(np.stack([Sdr,SV]))
        sj2,sj3,sv2,sv3=G.modes(np.stack([F*sf,F**2*sf,F*sfv,F**2*sfv]))
        Dds=[self.k*Sdr,2*self.c2*sj2,3*self.c3*sj3]
        Dvs=[self.k*SV,2*self.c2*sv2,3*self.c3*sv3]
        cands=[];grad=[]
        for j in range(3):
            U=-self.S(Y,d[j])
            H_U=self.S(V,d[j])+self.S(Y,Ld[j])+2*trace[j]+self.a*U
            JUdr=-self.S(dr,d[j])-self.S(Y,Dd[j])
            JTdr=-self.Aadj(d[j],dr)+Dds[j]
            JTV=-self.Aadj(d[j],V)+Dvs[j]
            g=self.cs*De0[j]+self.a*U-JTV
            cands.append(H_U+JTdr-JUdr);grad.append(g)
        return np.stack(cands,1),np.stack(grad,1)
    def check(self,Y):
        G=self.G;Y=Y[:1];n=G.N;k=self.k;c0=self.c0;c2=self.c2;c3=self.c3
        def dvec(X):
            F=G.field(X);sq,cb=G.modes(np.stack([F**2,F**3]));return [k*X+c0*self.e0,c2*sq,c3*cb]
        def U(X):return np.stack([-self.S(X,d)for d in dvec(X)],1)
        dr=sum(dvec(Y));c,g=self.compute(Y,dr)
        # Check exact Fourier S against the original dual implementation.
        pre=dual_setup(G);assert np.max(abs(self.S(Y,dr)-dual_S(G,Y,dr,pre)))<1e-8
        # Verify divergence identity and its gradient by independent finite-difference of full trace.
        # δ0 U = -cs*d0 + b0·U for full (unmasked) Fourier triads.
        def delta(X):
            d=dvec(X);v=U(X);return -self.cs*np.stack([z[:,G.i0].real for z in d],1)+np.einsum('nki,ni->nk',v,(-self.a*X).conj()).real
        direction=Y.copy();direction[:,G.i0]=.37;h=2e-6
        fd=-(delta(Y+h*direction)-delta(Y-h*direction))/(2*h)
        pred=np.einsum('nki,ni->nk',g,direction.conj()).real
        assert np.max(abs(fd-pred))<1e-6,(fd,pred)
        # Check weighted skew gradient identity by full explicit directional finite differences at small R only.
        if G.R==3:
            div=np.zeros((1,3));lap=np.zeros_like(c);Sdr=np.zeros_like(c)
            for i in range(G.i0,n):
                for z in ([1.]if i==G.i0 else [1/np.sqrt(2),1j/np.sqrt(2)]):
                    E=np.zeros_like(Y);E[:,i]=z;E[:,n-1-i]=np.conj(z)
                    h1=1e-4;up=U(Y+h1*E);um=U(Y-h1*E);dU=(up-um)/(2*h1)
                    lap+=(up+um-2*U(Y))/(h1*h1);div+=np.einsum('nki,ni->nk',dU,E.conj()).real
                    Sdr+=np.einsum('nki,ni->nk',dU,dr.conj()).real[...,None]*E[:,None]
            inv=-lap-(U(Y+h1*(-self.a*Y))-U(Y-h1*(-self.a*Y)))/(2*h1)+self.a*U(Y)
            Sdr-=(U(Y+h1*dr)-U(Y-h1*dr))/(2*h1)
            assert np.max(abs(div+self.cs*np.stack([z[:,G.i0].real for z in dvec(Y)],1)))<2e-5
            err=np.max(abs(inv+Sdr-c));assert err<2e-4,err
        else:err=0
        print('dual second identity check',G.R,'gradient FD',np.max(abs(fd-pred)),'full candidate FD',err,flush=True)
    def bank(self,Y,dr,P,pre):
        fd,gd=dual_eval(self.G,Y,P,pre)
        cand,grad=self.compute(Y,dr)
        # True gradient linear and constant, plus optional powers in zero mode.
        ip,iq,il,T,U,starts,oq,qs,mean,C=pre
        e0=np.broadcast_to(self.e0,Y.shape);z=Y[:,self.G.i0].real
        # original homogeneous cubic bank first seven, norm/cubic gradients last seven
        g3=gd[:,:len(C)]
        v3=np.einsum('nki,ni->nk',g3,Y.conj()).real/3
        z3=z[:,None,None]*g3+v3[:,:,None]*e0[:,None]
        gradextra=np.concatenate([Y[:,None],z[:,None,None]*e0[:,None],z3],1)
        g=np.concatenate([gd,gradextra,grad],1)
        return fd,np.concatenate([gd,gradextra,cand],1),g

def compute_one(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;H0=PARAM[R][1];m,mu=shift(M,H0);G=copy.copy(M);G.m=np.array(M.m,copy=True);G.m[0]=m;pre=dual_setup(G);obj=DualSecond(G,mu,H0,pre)
    y=np.arange(G.N)-G.i0;Y=(.003*np.cos(y)+.003j*np.sin(y))[None,:];obj.check(Y)
    panels=[]
    for root in ROOTS:
        X,Y,lw=proposal_shift(M,H0,m,mu,9,root);Cs=[];J=[]
        for i in range(0,len(X),8):
            x=X[i:i+8];y=Y[i:i+8];P,_=decompose(M,x,drift(M,x));P[:,M.i0]+=H0
            dr=P+(G.K+G.m[0])*y;F,Q,grad=obj.bank(y,dr,P,pre)
            v=np.concatenate([F[:,None],Q],1);Cs.append((v@v.conj().transpose(0,2,1)).real)
        C=np.concatenate(Cs);panels.append((X,Y,lw,C));print(R,root,'dual bank evaluated',flush=True)
    result=[]
    for held,(X,Y,lw,C) in enumerate(panels):
        _,_,lt,Ct=panels[1-held];wt=np.exp(lt[:256]-logsumexp(lt[:256]));train=np.einsum('n,nij->ij',wt,Ct[:256])
        # old first gauge gradient bank exactly as previous run; new bank includes high antisymmetric directions.
        k=len(pre[-1])*2+1;old=fit(train[:1+k,:1+k]);coef=fit(train);lev=[]
        for count in (256,512):
            w=np.exp(lw[:count]-logsumexp(lw[:count]));mean=np.einsum('n,nij->ij',w,C[:count])
            lev.append(dict(nodes=count,raw=float(np.sqrt(mean[0,0])),old=rms(mean[:1+k,:1+k],old),new=rms(mean,coef)))
        print(R,held,'old/new',lev[-1],flush=True)
        result.append(dict(held=held,old_beta=old.tolist(),beta=coef.tolist(),levels=lev))
    (HERE/f'R{R}_passive_full_field_dual_second.json').write_text(json.dumps(dict(R=R,H=H0,m=m,mu=mu,scope='actual full H known-passive second dual high Fourier antisymmetric gauge; 256 train/512 held mathematical QMC, no physical data',roots=result),indent=2)+'\n')
if __name__=='__main__':compute_one(int(sys.argv[1]))
