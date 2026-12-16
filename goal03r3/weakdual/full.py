"""Analytic IBP test for full Hermite trial. Diagnostic only, see design.md."""
from galerkin import *
sys.path.insert(0,str(base.parent/'adjoint'))
from pilot import space,spec
from ibp import integr
from scipy.sparse import csr_matrix

def static(x,y,fn):
    ux,uy,ell,G,H,F,_=fn(x,y)
    Fy=fn(y,x)[5]
    X=space(x);Y=space(y);d=Y-X
    J=spec((6*X+4*d)*d**2/12-.5*h*space(H)*Y*Y)-h*(K+1)*H
    J[ell>=0]=0
    t=space(Fy)
    HF=(K+1)*Fy+.5*spec(Y*Y*t)
    DF=.02*(spec(Y*space(K*Fy)+t*space(K*y))-K*spec(Y*t))
    return G,H,F,Fy,HF,DF,J,ell
nodes,weights=np.polynomial.legendre.leggauss(6)
class Full(Trial):
    def __init__(self,*args,quadratic=0.,control=False,**kw):
        super().__init__(*args,**kw)
        self.controlled=control
        self.quadratic=quadratic
        if quadratic:
            W,_,_,A=coeffs(*args,t=np.arange(64))
            f=.01*R
            c=mean0(f)
            D=[np.zeros_like(q)]
            for j in range(64):
                U=3*W[:,j]
                V=f-U
                M=np.bincount(J,weights=4*U*V/q[I],minlength=123)
                M+=(c-A[j])*U[ix[np.arange(123),np.arange(122,-1,-1)]]
                M+=A[j]*V[ix[np.arange(123),np.arange(122,-1,-1)]]
                D.append((1-2*h*lam*q)*D[-1]-quadratic*h*lam*M)
            self.radial=np.array(D).T[:,np.r_[self.t,self.t+1]]
        ok=(L<=61)&(I<=J)
        self.p,self.r=I[ok],J[ok]
        mul=3*(1+(self.p!=self.r))
        cells=L[ok,None]*self.n+np.arange(self.n)
        a,b=cells.reshape(-1),np.repeat(np.arange(len(cells)),self.n)
        self.oper=csr_matrix(((self.W[ok,:self.n]*mul[:,None]).reshape(-1),(a,b)),shape=(62*self.n,len(cells)))
        self.fac=np.ones(62)*2
        self.fac[61]=1
    def grad(self,x):
        u=(self.oper@(x[:,self.p]*x[:,self.r]).T).T.reshape(len(x),62,self.n)
        u[:,61]+=self.D[:self.n]
        return u
    def pair(self,x,y,fn,Z,c0):
        launch,sub=c0
        G,H,F,Fy,HF,DF,J,ell=static(x,y,fn)
        A=(gaussian(G,x,y)*np.exp(np.minimum(ell,0)))[:,None]
        Sx=scalar(y-x+h*G,F)/2
        Sy=scalar(x-y+h*H,Fy)/2
        Ax=h*norm(F)/4;Ay=h*norm(Fy)/4
        b0=.5*scalar(G+H-J,Fy)
        b1=-.5*(h*scalar(Fy,HF)+scalar(DF,x-y+h*H))
        b2=h*.5*scalar(Fy,DF)
        b3=.5*scalar(F,J)
        bv=np.stack((b0,b1,b2),1)
        X,Xp=np.split(Z,2,1)
        Y=self.score(y,True)
        za,zb=np.split(self.z,2)
        u=herm(X,za);up=herm(Xp,zb);w=herm(Y,za)
        gu=self.grad(x);gv=self.grad(y);gm=self.grad(.5*(x+y))
        def dot(a,b):
            if b.ndim==2:return np.einsum('bjt,bj,j->bt',a,b[:,:62].conj(),self.fac).real
            return np.einsum('bjt,bjt,j->bt',a,b.conj(),self.fac).real
        F0=dot(gv,Fy)
        gy=dot(gv,y-x);gx=dot(gu,y-x)
        # f(s) cubic via endpoint Hermite. gradient(s) quadratic.
        gt=4*gm-2*(gu+gv);gd=gv-gu+gt
        v0=dot(gu,J-G);v1=dot(gd,J-G);v2=-dot(gt,J-G)
        c0=dot(gu,gu);c1=2*dot(gu,gd);c2=dot(gd,gd)-2*dot(gu,gt)
        c3=-2*dot(gd,gt);c4=dot(gt,gt)
        if self.controlled:
            ell=h*scalar(q*(x+.5*(y-a*x)),Fy)[:,None]-launch/lam
            ell=ell-dot(gu+.5*gd-gt/3,(1-a)*x)+4*h*self.lap[:self.n]*(x[:,61,None].real/6+y[:,61,None].real/3)-sub
        if self.quadratic:
            dr=self.radial[:,:self.n]
            R0,Rp=np.split((abs(x)**2-1/q)@self.radial,2,1)
            Rd=2*((y-x)*x.conj()).real@dr
            Rt=abs(y-x)**2@dr
            Ry=R0+Rd+Rt
            V0=2*((J-G)*x.conj()).real@dr
            Vd=2*((J-G)*(y-x).conj()).real@dr
            lapr=2*dr.sum(0)
            def dprod(s,Z):
                return np.einsum('bjt,bj,j,jt->bt',s,Z[:,:62].conj(),self.fac,2*dr[:62]).real
            h0=dprod(gu,x)
            h1=dprod(gd,x)+dprod(gu,y-x)
            h2=-dprod(gt,x)+dprod(gd,y-x)
            h3=-dprod(gt,y-x)
            dy=2*(Fy*y.conj()).real@dr
        odd=even=0
        for s,wgt in zip((1+nodes)*.5,weights*.5):
            U=(1-s)**2*((1+2*s)*X+s*gx)+s*s*((3-2*s)*Y+(s-1)*gy)
            G1=v0+s*(v1+s*v2)
            G2=c0+s*(c1+s*(c2+s*(c3+s*c4)))
            lap=2*self.lap[:self.n]*((1-s)*x[:,61,None].real+s*y[:,61,None].real)
            f=herm(U,za)
            B=G1+2*s*lap
            odd=odd+wgt*((1+f[2])*B+2*s*U*G2)
            even=even+wgt*((U+f[3])*B+2*s*(1+f[2])*G2)
            if self.quadratic:
                C=V0+s*(Vd+2*lapr)
                D=R0+s*(Rd+s*Rt)
                odd+=wgt*(C*U+B*D+4*s*(h0+s*(h1+s*(h2+s*h3))))
                even+=wgt*C
        vals=[]
        for r in [1,-1]:
            V=integr(Sy,Ay,r)
            By=(V*bv).sum(1)[:,None]
            Bx=(b3*integr(Sx,Ax,r)[:,0])[:,None]
            wx=1+r*(X+u[3])+u[2]+u[4]
            wy=1+r*(Y+w[3])+w[2]+w[4]
            dw=r*(1+w[2])+Y+w[3]
            fw=dw*F0
            if self.quadratic:
                wx+=R0*(1+r*X)
                wy+=Ry*(1+r*Y)
                fw+=dy*(1+r*Y)+r*Ry*F0
            vals.append(By*wy-Bx*wx-V[:,0,None]*fw)
        r,t=vals
        odd=h*A*(odd+.5*(r-t))-Xp+X-up[3]+u[3]
        even=h*A*(even+.5*(r+t))-up[2]+u[2]-up[4]+u[4]
        if self.quadratic:
            even+=R0-Rp
            odd+=R0*X-Rp*Xp
        if self.controlled:
            odd-=lam*ell*(1+u[2])
            even-=lam*ell*(X+u[3])
        return np.stack((odd,even),-1)
def checks():
    x=aux(np.random.default_rng(223315),64)/np.sqrt(q)
    r=aux(np.random.default_rng(227976),64)/np.sqrt(q)
    trial=Full()
    d=trial.derivative(x,r)
    v=np.einsum('bjt,bj,j->bt',trial.grad(x),r[:,:62].conj(),trial.fac).real
    assert abs(d-v).max()<1e-12
    e=2e-4
    u=trial.score(x,True)
    z=trial.score(x+e*r,True)-trial.score(x-e*r,True)
    assert abs(d-z/(2*e)).max()<1e-7
    lap=0
    for i in range(123):
        b=np.zeros_like(x)
        if i<61:b[:,i]=b[:,122-i]=2**-.5
        if i>61:b[:,i]=1j*2**-.5;b[:,122-i]=-1j*2**-.5
        if i==61:b[:,61]=1.
        lap+=trial.score(x+b,True)+trial.score(x-b,True)-2*u
    assert abs(lap-2*trial.lap[:trial.n]*x[:,61,None].real).max()<1e-10
    print('gradient, laplacian',abs(v-d).max(),abs(lap-2*trial.lap[:trial.n]*x[:,61,None].real).max())
if __name__=='__main__':
    checks()
    extra=sys.argv[5:]
    run(*map(int,sys.argv[1:4]),float(sys.argv[4]),trial=Full(float(sys.argv[4]),quadratic=float(extra[0]) if extra else 0., control=bool(extra)))
