"""Alternating cone/affine projection; proposals only."""
from model import *
def problem(C=50,T=30,slack=1e-5):
    P,sizes,c,k=setup()
    i,a,r,z,b,V,h,w=np.asarray(c,dtype=np.int64).T
    t=np.where(h==1,V/T,V*C/(4*T*T))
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
        y0[f]=y;y0[e]=y;y0[anchors]=1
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
                print(C,j,v,flush=True)
                if v>0:return y
            u=cone(2*y-x)
            x+=1.6*(u-y)
        print(C,it,residual(y),flush=True)
        return y
    return run,mats
if __name__=='__main__':
    import sys
    for c in sys.argv[1:]:problem(float(c))[0]()
