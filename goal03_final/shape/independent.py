"""Independent OU quadrature and projection on time-odd coordinates. One BLAS thread."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var] = '1'
import itertools as it
import json
from pathlib import Path
import numpy as np

D = Path(__file__).resolve().parent
Y = np.loadtxt(D.parent/'ou_weights.csv', delimiter=',',skiprows=1)
ticks = Y[:,:4].astype(int)
idx = list(map(tuple,ticks))
rev = np.array([idx.index((4-i,4-j,4-l,4-k)) for i,j,k,l in idx])
assert np.array_equal(rev[rev], np.arange(375))
wt = (Y[:,4]-Y[rev,4])/2
mom = np.array([[1,0],[1,2],[-1,-1],[-1,-1]])
assert set(sum((x+y)**2) for x,y in it.combinations(mom,2)) == {1,8}
times = ticks.T/250
v = np.array(json.loads((D.parents[1]/'goal03r4_next/baseline.json').read_bytes())['development']['camera_noise'])
nu = v[[0,2,1,1]]
dot = lambda x,y: -9*(x@y)


def response(q,t,source):
    """Stationary OU moment with additive equal-time forcing on the specified legs.
    On each time slice advance all later legs, integrating their sources analytically."""
    q = q.reshape((-1,)+(1,)*(len(t.shape)-1))
    source = source.reshape(q.shape)
    knots = np.sort(t,axis=0)
    f = source.sum()/q.sum()*np.exp(-np.sum(q*(t-knots[0]),axis=0))
    for a,b in zip(knots[:-1],knots[1:]):
        live = t>=b
        c = np.sum(source*live,axis=0)
        slope = 2*(q*live).sum(axis=0)-q.sum()
        z = slope*(b-a)
        gain = np.divide(np.expm1(z),z,out=np.ones_like(z),where=(z!=0))
        f += c*np.exp(-np.sum(q*abs(t-a),axis=0))*(b-a)*gain
    return f


def columns(m,order):
    rate = lambda x: m+9*np.sum(x*x,axis=-1)
    q = rate(mom)
    legs = range(4)
    gg,gp = np.zeros((2,len(idx)))
    init = np.zeros((2,4,len(idx)))
    cubic = [response(q,times,np.eye(4)[i]*q[i]/np.prod(q)) for i in legs]
    contact = {}
    label = {(0,1):0,(0,2):1,(1,2):2,(2,2):3}
    nodes,weights = np.polynomial.legendre.leggauss(order)
    # Integrate the outer vertex in the two-root representation, with no clipping.
    edges = np.array([-3.,-1.5,-.75,-.375,-.1875,-.09375,-.046875,-.0234375,0,.004,.008,.012,.016])
    z = ((edges[:-1]+edges[1:])[:,None]+np.diff(edges)[:,None]*nodes).ravel()[:,None]/2
    dw = (np.diff(edges)[:,None]*weights).ravel()[:,None]/2
    for i,j in it.permutations(legs,2):
        k,l = sorted(set(legs)-{i,j})
        a,b,c = mom[i]+mom[j],mom[k],mom[l]
        t,u,y,h = times[[i,j,k,l]]
        key = label[tuple(sorted([min(i,2),min(j,2)]))]
        R = rate(np.array([a,b,c]))
        force = 2*np.array([dot(b,c),dot(a,c),dot(a,b)])*R/np.prod(R)
        source = 2*dot(-mom[j],a)
        Ct = np.exp(-q[j]*abs(t-u))/q[j]
        gp -= Ct*response(R,np.array([t,y,h]),force)
        init[0,key] -= Ct*np.exp(-R[0]*t-R[1]*y-R[2]*h)
        if i<j:
            # Simultaneous noise contact on i,j acts only up to the earlier time.
            r = np.array([q[i]+q[j],q[k],q[l]])
            block = response(r,np.array([np.minimum(t,u),y,h]),np.array([1/(q[k]*q[l]),0,0]))
            contact[i,j] = block*np.exp(-q[i]*np.maximum(t-u,0)-q[j]*np.maximum(u-t,0))
        # The nested contraction appears once, each disjoint two-root tree twice.
        tri = response(R,np.array(np.broadcast_arrays(z,y,h)),force*np.array([1,.5,.5]))
        prop = source*np.where(z<t,dw*np.exp(q[i]*(z-t)-q[j]*abs(u-z))/q[j],0.)
        gg += (prop*tri).sum(axis=0)
        init[1,key] += (prop*np.exp(-R[0]*z-R[1]*y-R[2]*h)*(z>0)).sum(axis=0)
    shape = np.array([gp,gg,cubic[0],cubic[1],cubic[2]+cubic[3],np.exp(-q@times),
           contact[0,1],contact[0,2]+contact[0,3],contact[1,2]+contact[1,3],contact[2,3],
           *init[0],*init[1]]).T
    return shape-shape[rev]


def geom(m):
    # Use the symmetric tensor square of the b covariance for the last two legs.
    d = abs(np.subtract.outer(np.arange(5),np.arange(5)))*.004
    a,c,b,_ = [np.exp(-r*d)/r+v*np.eye(5) for r,v in zip(m+9*np.sum(mom*mom,axis=1),nu)]
    pairs = list(it.combinations_with_replacement(range(5),2))
    sym = np.array([[b[i,k]*b[j,l]+b[i,l]*b[j,k] for k,l in pairs] for i,j in pairs])
    return np.kron(np.kron(a,c),sym)/2


def check(m):
    G = geom(m)
    H = columns(m,16)
    diff = np.max(abs(H-columns(m,12)))
    assert diff<1e-13
    keep = np.arange(len(rev)) < rev
    pairs = (ticks[:,0]==ticks[:,1]) & (ticks[:,2]==ticks[:,3])
    out = {}
    for key,mask in [('25',keep & pairs),('375',keep)]:
        # Euclidean orthonormal basis of the time-odd part before whitening.
        basis = (np.eye(len(rev))-np.eye(len(rev))[rev])[mask]/np.sqrt(2)
        evals,U = np.linalg.eigh(basis@G@basis.T)
        assert evals[0]>0
        P = U.T@basis/np.sqrt(evals[:,None])
        x = P@H
        for mode,count in [('base',6),('extended',18)]:
            N = x[:,1:count]
            N = N/np.linalg.norm(N,axis=0)
            co,_,rank,_ = np.linalg.lstsq(N,x[:,0],rcond=1e-9)
            w = x[:,0]-N@co
            out[key+'_'+mode] = dict(rank=int(rank),eta=w@w/(x[:,0]@x[:,0]),response=np.linalg.norm(w))
    out.update(max_column_change=diff, export_variance=wt@G@wt,export_response=wt@H[:,0],
               export_init4_projection=wt@H[:,5],
               export_bare_leakage=wt@H[:,1],max_export_nuisance=max(abs(wt@H[:,1:])))
    if m>2:
        assert abs(out['export_variance']-1)<1e-8
        assert abs(out['export_response']-.48295852)<1e-7
        assert out['max_export_nuisance']<1e-9
        assert abs(out['375_extended']['eta']-.48363879)<1e-7
    else:
        assert abs(out['375_extended']['eta']-.49467201)<1e-7
    return out


if __name__=='__main__':
    print(json.dumps({str(m):check(m) for m in (1.,2.670105867352688)},indent=2))
