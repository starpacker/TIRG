"""Real-displacement comparison for the rank-one tilted pupil pilot."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'pupil'))
import protect as p
from protect import np
def check():
    rng=np.random.default_rng(951367122)
    env=p.Pupil()
    x,g=p.draw(rng,64),p.draw(rng,64)
    # g is a directional vector in physical Fourier coordinates, whiten it to unit length
    scale=np.sqrt(np.sum(np.abs(g[:,:123])**2*p.Q,axis=1)+np.sum(np.abs(g[:,123:])**2,axis=1))
    g/=scale[:,None]
    radii=np.array([0.,.2,.5,1.,1.5,2.,3.,4.,5.,6.])
    j=p.coeffs(env,x,g)
    v=p.bound(j,radii,radii)
    out=[]
    for i,t in enumerate(radii):
        z=x+t*g
        w,y=p.one(env,z)
        norm=p.measure(y,y)[:,:2]
        d=p.weak.density(z[:,:123])
        assert abs(d[:,:,-1]).max()<1e-10
        signed=(y[:,2]+(d*y[:,:2]).sum(1)).sum(1)
        true=np.column_stack((np.sqrt(norm*w[:,None]/1.273),abs(signed)*w/1.313))
        assert np.all(true<=v[:,:,i]+1e-8)
        out.append(np.max(true/v[:,:,i],axis=0))
    print('radii',radii)
    print('largest observed amplitude fraction',np.array(out))
if __name__=='__main__':check()
