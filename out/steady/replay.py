from kernel import *
import json
from direction_affine_field import capture
from bounded_finite_drive import weights
from parity_reference import log_weight,mask,W
# No independent draws. Recover the same forward innovations from the saved seed schedule.
data=np.load('anchor.npz')
p,y,var,orient,score=capture(.02,8)
assert np.array_equal(var,data['var'])
noise=np.concatenate(y)-np.concatenate([z[3] for z in p])
assert np.max(abs(np.where(orient[:,None,None],np.concatenate(y)[:,::-1],np.concatenate(y))-data['y']))<1e-11
g=.02
def original():
    from direction_affine_field import code
    draw=code('bounded_finite_drive.py','return X1,z,U,fil,S','return X0,drive,sign,zs,us,fwd,sc')['draw']
    rng=np.random.default_rng(618107)
    for k in range(2):
        X,G,sign,Z,U,film,S=draw(rng,4)
        assert np.array_equal(sign,orient[4*k:4*k+4])
        assert np.array_equal(film,p[k][3])
        for _ in range(2):rng.normal(size=film.shape)
        xs=[];mx=0;acc=0;A=0
        for j in range(64):
            b,f,H=mix_front(X)
            z=Z[j]-np.sqrt(.001/2)*G[:,None,None,None]*f
            xx,take,prop,vals=step(X,z,U[j],.001,G)
            assert (scale(X,.001)==1).all() and (scale(prop,.001)==1).all()
            a,s,v,r,w=evaluate(X,prop,.001)
            aa,rr,ww,ss,vv=evaluate(prop,X,.001)
            assert max(abs(a+aa).max(),abs(rr-r).max(),abs(ww-w).max())<1e-11
            # independent forward / backward Gaussian comparison for accepted proposals
            bg,fg,hg=mix_front(prop)
            e=prop-X-.001*(b+g*f);back=X-prop-.001*(bg+g*fg)
            exact=(dot(back,back)-dot(e,e))/.004+np.minimum(0,a)-np.minimum(0,-a)
            err=abs(exact-(H-hg+g*(s-r)-g*g*(v-w)))
            assert err.max()<1e-9
            mx=max(mx,np.sqrt(dot(prop,prop)).max(),np.sqrt(dot(X,X)).max())
            X=xx;acc+=take;A+=g*g*v
            if j+1 in [48,52,56,60,64]:xs.append(X[(slice(None),*ix)])
        movies=np.stack(xs,axis=1)
        print('batch',k,'max radius',mx,'moves',acc,'clock',A,'film error',abs(movies-film).max())
        assert np.max(abs(movies-film))<1e-10
        yield movies
movies=np.concatenate(list(original()))
# Use original pairs of innovations to test only the long-field guard and symmetry, both resolutions.
X=p[0][0];Z=p[0][1][70];U=p[0][2][70]
for h in (.001,.0005):
 r=30*(.001/h)**.05
 for mult in (0.05,1.,1.35,1.65,2.1,10.,100.):
    x=X*(r*mult/np.sqrt(dot(X,X)))[:,None,None,None]
    z,t,y,stats=step(x,Z,U,h,g)
    zz,tt,yy,_=step(-x,-Z,U,h,-g)
    assert np.array_equal(t,tt) and abs(z+zz).max()<1e-10
    branch=step(x,Z,U,h,g,True)[-1];b,f,H=terms(x,h,branch);by,fy,Hy=terms(y,h,branch)
    a,s,v,rs,rv=evaluate(x,y,h,branch)
    if np.all(scale(x,h)==0) and np.all(scale(y,h)==0):
        assert not np.any(f) and not np.any(b) and not np.any(fy)
        assert np.array_equal(a,H-Hy)
    print('guard',h,mult,scale(x,h)[0],t.sum())
