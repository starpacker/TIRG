"""A direct 123-component ordered-pair derivative, independent of the sparse C adjoint."""
import os
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
from angle import *
from itertools import product
sys.path.insert(0,str(cone))
import formal as f
labels=np.array([v for v in product(range(-3,4),repeat=3) if sum(a*a for a in v)<=9])
inv=1/np.sqrt(2.+9*(labels**2).sum(1))
P=np.zeros((123,123),complex)
for j in range(61):
    P[j,j]=P[122-j,j]=1/np.sqrt(2)
    P[j,j+61]=1j/np.sqrt(2)
    P[122-j,j+61]=-1j/np.sqrt(2)
P[61,122]=1
P*=inv[:,None]
O=labels[:,None]+labels[None,:]
index=(O[...,0]+6)*169+(O[...,1]+6)*13+(O[...,2]+6)
force=-9*(labels@labels.T)
M=labels*labels
visible=((M.sum(1)>0)&(M.sum(1)<=9))
def flat(v):
    return (v[:,0]+6)*169+(v[:,1]+6)*13+(v[:,2]+6)
loc=flat(labels)
mask=np.zeros(13**3,bool);mask[loc[visible]]=True
mask0=np.zeros_like(mask);mask0[loc[61]]=True
def exact(u,derivative=True):
    x=P@u
    z=np.zeros(13**3,complex)
    np.add.at(z,index,force*(x[:,None]*x[None,:]))
    h=np.linalg.norm(z[mask])
    if not derivative:return np.linalg.norm(z[mask|mask0])
    # B(v)=P_vis |grad v|^2. Derivative of ||B(v)||^2 / 4, by polarization.
    tang=((np.where(mask,z.conj(),0)[index]*force)@x@P).real
    tang-=u*np.dot(tang,u)
    return [z[loc[61]].real,h,np.linalg.norm(tang),np.linalg.norm(z[~mask0])]
def check():
    owner,fn=f.build()
    e=np.eye(123)
    y=[e[122],e[0],e[60],e[61],e[5]+e[85],e[122]-e[51]]
    y.extend(np.cos(np.arange(123)**2/(1+k)) for k in range(5))
    Y=np.array(y)
    Y/=np.linalg.norm(Y,axis=1)[:,None]
    direct=np.stack([exact(u) for u in Y])
    actual=f.evaluate(fn,f.structure(),Y)
    delta=np.max(np.abs(actual-direct),axis=0)
    assert np.max(delta)<1e-10
    n=0;worst=0
    for u,(a,h,l,g) in zip(Y,direct):
        for v in Y:
            w=v-np.dot(u,v)*u
            if np.linalg.norm(w)<1e-8:continue
            w/=np.linalg.norm(w)
            for raw in f.radii[1:]:
                r=raw/1000
                d=.993*r
                z=u*np.sqrt(1-d*d)+w*d
                t=np.hypot(.976,np.sqrt(h*h+4*r*l+4*r*r*(.976**2+3.267*g))+3.087*r*r)
                x=exact(z,False)
                assert x<=t
                n+=1
                worst=max(worst,x/t)
    print('ordered-pair maximum absolute discrepancies',delta)
    print('deterministic radius checks and largest actual/score',n,worst)
if __name__=='__main__':
    assert __debug__
    check()
