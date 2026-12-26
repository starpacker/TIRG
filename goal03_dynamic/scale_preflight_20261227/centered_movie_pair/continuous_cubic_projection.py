"""Continuous Gaussian conditional projection of the odd log products.
Stratonovich polynomial contracts via derivative of covariance, not polygonal discretization.
Numerical time quadrature (not directed-rounded enclosure).
"""
from odd_degreefive_cov import *
Tf=np.arange(5)*.004
RC=np.exp(-q[obs,None,None]*abs(Tf[None,:,None]-Tf[None,None,:]))/q[obs,None,None]+nu[:,None,None]*np.eye(5)[None]
Rinv=np.linalg.inv(RC)
class Cond:
    def __init__(self,cam):
        # cam frames,batch,6
        self.beta=np.linalg.solve(RC,cam.transpose(2,0,1))
        self.B=cam.shape[1]
    def crossframe(self,t):
        d=t-Tf;u=np.exp(-q[obs,None]*abs(d)[None])/q[obs,None]
        return u,-q[obs,None]*np.sign(d)[None]*u
    def m(self,t):
        u,du=self.crossframe(t)
        M=np.zeros((self.B,N),complex);dM=M.copy()
        M[:,obs]=np.einsum('ki,kib->bk',u,self.beta);dM[:,obs]=np.einsum('ki,kib->bk',du,self.beta)
        return M,dM
    def cv(self,t,s):
        d=t-s;a=np.exp(-q*abs(d))/q;da=-q*np.sign(d)*a
        u,du=self.crossframe(t);f,_=self.crossframe(s)
        rhs=np.einsum('kij,kj->ki',Rinv,f)
        a[obs]-=np.sum(u*rhs,axis=1);da[obs]-=np.sum(du*rhs,axis=1)
        return a,da
    def local(self,t):
        v,dv=self.cv(t,t)
        # self Stratonovich covariance Cov(Y_t,dY_t)=.5 total derivative of variance
        # derivative of conditional correction from one argument (OU cusp symmetric derivative zero).
        return v,dv

def gauss(a,b,J):
    x,w=np.polynomial.legendre.leggauss(J)
    return (a+b)/2+(b-a)*x/2,(b-a)*w/2

def static_cross(C,s,R1,R2,R3=None):
    # R coefficients local T(Y_s) in conditional Wick; mean ignored by symmetry
    B=C.B;ans=np.zeros((B,3),complex)
    for e,sg in [(0.,.5),(.016,-.5)]:
        M,_=C.m(e);v,_=C.local(e);vts,_=C.cv(e,s)
        ans[:,0]+=sg*np.sum((lin-base)[None]*vts[None]*R1[:,::-1],axis=1)
        for a in range(3):
            x,y=[j for j in range(3)if j!=a]
            k,l,m=T[:,a],T[:,x],T[:,y]
            ans[:,0]+=sg*np.sum(coef[None]*vts[k][None]*R1[:,122-k]*(M[:,l]*M[:,m]+(l+m==122)[None]*v[l][None]),axis=1)
            ans[:,1]+=2*sg*np.sum(coef[None]*M[:,k]*vts[l][None]*vts[m][None]*R2[:,122-l,122-m],axis=1)
        if R3 is not None:
            ti=tri_lookup[122-T[:,0],122-T[:,1]]
            ans[:,2]+=6*sg*np.sum(coef[None]*np.prod(vts[T],axis=1)[None]*R3[:,ti],axis=1)
    return ans

def line_cross(C,t,s,R1,R2,R3=None):
    M,Mdot=C.m(t);v,dv=C.local(t);c,cd=C.cv(t,s)
    B=C.B;ans=np.zeros((B,3),complex)
    Y=[M,M,Mdot];V=[c,c,cd]
    def cov(x,y,l,m):
        return (l+m==122)[None]*(dv[l][None] if (x==2 or y==2) else v[l][None])
    for a in range(3):
        x,y=[j for j in range(3)if j!=a]
        k,l,m=D[:,a],D[:,x],D[:,y]
        ans[:,0]+=.5*np.sum(dc[None]*V[a][k][None]*R1[:,122-k]*(Y[x][:,l]*Y[y][:,m]+cov(x,y,l,m)),axis=1)
        ans[:,1]+=np.sum(dc[None]*Y[a][:,k]*V[x][l][None]*V[y][m][None]*R2[:,122-l,122-m],axis=1)
    if R3 is not None:
        ti=tri_lookup[122-D[:,0],122-D[:,1]]
        ans[:,2]+=3*np.sum(dc[None]*c[D[:,0]][None]*c[D[:,1]][None]*cd[D[:,2]][None]*R3[:,ti],axis=1)
    return ans

def integrate_A(C,s,R1,R2,R3,J):
    # include camera frame boundaries and s cusp explicitly.
    cut=np.array(sorted(set(Tf.tolist()+[float(s)])))
    ans=static_cross(C,s,R1,R2,R3)
    for a,b0 in zip(cut[:-1],cut[1:]):
        if b0-a<1e-15:continue
        x,w=gauss(a,b0,J)
        for t,ww in zip(x,w):ans+=ww*line_cross(C,t,s,R1,R2,R3)
    assert np.max(abs(ans.imag))<1e-10
    return ans.real

def cont_project(C,J=4,dyn=True,full_rank3=False):
    out=np.zeros((C.B,3));nt=out.copy()
    for s in [0.,.016]:
        M,_=C.m(s);v,_=C.local(s);r1,r2=coeff_endpoint(M,v)
        out+=integrate_A(C,s,.5*r1,.5*r2,None,J)
    if dyn:
        for a,b0 in zip(Tf[:-1],Tf[1:]):
            x,w=gauss(a,b0,J)
            for s,ww in zip(x,w):
                m,_=C.m(s);v,_=C.local(s);A,B,T3=coeff(m,v,full_rank3)
                nt+=ww*integrate_A(C,s,A,B,T3,J)
    return out,nt

def audit():
    rng=np.random.default_rng(202612270519);J=5
    # draw camera from exact OU at frame grid, independent measurement noise
    dt=.004;n=4;A,Pc=camera_operator(dt)
    x=realnoise(rng,1);z=np.array([realnoise(rng,1)for _ in range(n)]);eta=np.array([realnoise(rng,1)[:,obs]for _ in range(5)])
    cam=(A@np.concatenate([x[None,:,obs],z[:,:,obs],eta],axis=0).transpose(2,0,1)).transpose(1,2,0)
    con=Cond(cam)
    # exact conditional means/covariance reproduce prior discrete helper
    s,p,e=projection(x,z,eta,'camera',Pc);M=oupath(s,p,dt);C=covariances(dt)
    err=max(np.max(abs(con.m(t)[0]-M[j]))for j,t in enumerate(Tf))
    ce=max(np.max(abs(con.cv(t,s)[0]-C[:,i,j]))for i,t in enumerate(Tf)for j,s in enumerate(Tf))
    assert max(err,ce)<1e-12
    start=time.time();pred=[]
    for GQ in (3,5,8):
        r,d=cont_project(con,GQ);pred.append([GQ,r[0].tolist(),d[0].tolist(),time.time()-start]);print('continuous',pred[-1],flush=True)
    rev=cont_project(Cond(cam[::-1]),3)
    rev_err=max(np.max(abs(np.array(pred[0][i+1])+rev[i][0]))for i in (0,1))
    assert rev_err<1e-11
    rows=[]
    for dt in (.004,.002,.001,.0005):
        t=np.linspace(0,.016,round(.016/dt)+1)
        M=np.array([con.m(x)[0]for x in t]);C=np.stack([np.stack([con.cv(x,y)[0]for y in t],axis=1)for x in t],axis=1)
        a=project(M,C);b=project_dynamic(M,C,dt)
        rows.append([dt,float(a[0]),b[0].tolist()]);print('polygon',rows[-1],flush=True)
    out=dict(scope='continuous OU conditional polynomial projection via exact Stratonovich covariance derivative with split deterministic Gaussian quadrature, not a directed-rounded physical KL',seed=202612270519,mean_grid_error=float(err),cov_grid_error=float(ce),continuous=pred,polygon=rows,reversal_error=float(rev_err),elapsed=time.time()-start)
    print(json.dumps(out),flush=True);(here/'continuous_cubic_projection.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':audit()
