"""Inner-MC-free continuous leading polynomial signal diagnostic (not actual KL)."""
from continuous_cubic_projection import *
from strato_quadratic_control import hcoef
class Tilted:
    def __init__(self,C,h):
        self.C=C;self.h=h;self.me=np.stack([C.m(0.)[0],C.m(.016)[0]],axis=1)
        S=np.array([[C.cv(t,s)[0]for s in [0.,.016]]for t in [0.,.016]]).transpose(2,0,1)
        G=np.stack([hcoef,-hcoef],axis=1)
        self.P=np.linalg.solve(np.eye(2)[None]-h*S*G[:,None,:],np.eye(2)[None]*G[:,:,None])
        # G (I-h S G)^-1, correct matrix symmetric
        self.P=G[:,:,None]*np.linalg.inv(np.eye(2)[None]-h*S*G[:,None,:])
    def local(self,t):
        m,_=self.C.m(t);v,_=self.C.local(t)
        U=np.column_stack([self.C.cv(t,e)[0]for e in [0.,.016]])
        w=np.einsum('ki,kij->kj',U,self.P)
        m=m+self.h*np.einsum('ki,bik->bk',w,self.me)
        v=v+self.h*np.sum(w*U,axis=1)
        return m,v
def e_expect(C,h,J=4):
    tilt=Tilted(C,h)
    m,v=tilt.local(0.);a=initpoly(m,v,fields(m))
    m,v=tilt.local(.016);a=.5*(a+initpoly(m,v,fields(m)))
    for i,j in zip(Tf[:-1],Tf[1:]):
        x,w=gauss(i,j,J)
        for p,ww in zip(x,w):
            m,v=tilt.local(p);D,O,diag,sq,_=stats(m,v,np.ones(N))
            EDY=(D.conj()*m).real+diag[:,None]*v[None]
            div=N*(c1-.5*(dot(m,m)+v.sum()))
            a+=ww*(.5*np.sum(q[None]*EDY,axis=1)-.25*sq-.5*div)
    return a

def run(seed,outer=48,B=8):
    rng=np.random.default_rng(seed);dt=.004;n=4;A,Pc=camera_operator(dt);vals=[];start=time.time()
    for i in range(0,outer,B):
        x=realnoise(rng,B);z=np.array([realnoise(rng,B)for _ in range(n)]);eta=np.array([realnoise(rng,B)[:,obs]for _ in range(5)])
        cam=(A@np.concatenate([x[None,:,obs],z[:,:,obs],eta],axis=0).transpose(2,0,1)).transpose(1,2,0)
        C=Cond(cam);r,d=cont_project(C,3)
        m0,_=C.m(0.);mt,_=C.m(.016)
        ae=.5*np.sum(hcoef[None]*(abs(m0)**2-abs(mt)**2),axis=1)
        h=.0001
        aeE=ae*e_expect(C,0)+(e_expect(C,h)-e_expect(C,-h))/(2*h)
        tot=ae+aeE+r.sum(1)+d.sum(1)
        vals.append(np.column_stack([ae,aeE,r.sum(1),d.sum(1),tot]))
        print(seed,i+B,time.time()-start,flush=True)
    V=np.concatenate(vals);s=V*V
    ret=dict(scope='continuous second-order polynomial projected exactly in hidden Gaussian variables, time Gauss-Legendre J3 diagnostic; unnormalized ν3 leading control only, NOT physical KL',seed=seed,outer=outer,mean=V.mean(0).tolist(),square=s.mean(0).tolist(),square_SE=(s.std(0,ddof=1)/np.sqrt(outer)).tolist(),elapsed=time.time()-start)
    np.savez_compressed(here/f'cont_signal_{seed}.npz',values=V);print(json.dumps(ret),flush=True);return ret
if __name__=='__main__':
    out=[]
    for seed in (202612270522,202612270523):
        out.append(run(seed,32,8));(here/'continuous_poly_signal.json').write_text(json.dumps(out,indent=2)+'\n')
