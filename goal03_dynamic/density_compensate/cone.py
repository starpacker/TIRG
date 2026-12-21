"""Alternating cone/affine projection; proposals only."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_sos'))
from model import *
setup=cache(setup)
def problem(C=25,T=30,slack=1e-5,delta=6,d=12):
    P,sizes,c,k=setup()
    i,a,r,z,b,V,h,w=np.asarray(c,dtype=np.int64).T
    t=np.where(h==1,(V-delta)/T,V*C/(4*T*T))
    norm=np.bincount(z,b*b/w)
    goal=np.bincount(z,b*t)
    pm=(b/w)/norm[z]
    data=[np.zeros((n,n)) for n in sizes]
    offsets=np.cumsum([0]+[m*m for m in sizes])
    n=np.array(sizes)[i]
    f=offsets[i]+a*n+r
    e=offsets[i]+r*n+a
    anchors=np.array([offsets[j+1]-1 for j,p in enumerate(sorted(P)) if 0<K(p)<=81])
    assert len(set(f)|set(e)|set(anchors))==offsets[-1]
    def project(u):
        x=(u[f]+u[e])/2
        y=x+pm*(goal-np.bincount(z,b*x))[z]
        y0=u.copy()
        y0[f]=y;y0[e]=y;y0[anchors]=[1+d/K(p) for p in sorted(P) if 0<K(p)<=81]
        return y0
    def mats(u):return [u[offsets[j]:offsets[j+1]].reshape(m,m) for j,m in enumerate(sizes)]
    def cone(u):
        y=np.empty_like(u)
        for d,m in zip(mats(y),mats(u)):
            l,v=np.linalg.eigh(m)
            d[:]=(v*np.maximum(l,slack))@v.T
        return y
    def residual(x):return min(np.linalg.eigvalsh(m)[0] for m in mats(x))
    def run(it=1000):
        x=project(np.zeros(offsets[-1]))
        for j in range(it):
            y=project(x)
            if j%100==0:
                v=residual(y)
                print((delta,d,C,j,v),flush=True,file=sys.stderr) if j%500==0 else None
                if v>0:return y
            u=cone(2*y-x)
            x+=1.6*(u-y)
        print((delta,d,C,it,residual(y)),flush=True,file=sys.stderr)
        return y
    return run,mats
if __name__=='__main__':
    for delta,d,C in [(6,12,18),(9,12,18),(6,0,24),(7,12,22),(5,0,24),(7,12,24)]:
        run,mat=problem(delta=delta,d=d,C=C)
        t=mat(run(500))
        print(delta,d,C,min(np.linalg.eigvalsh(q)[0]for q in t),flush=True)
