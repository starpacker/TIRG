"""TIRG Phase 03 planning check. Deterministic Gaussian response only.
Usage: OPENBLAS_NUM_THREADS=1 python3 TIRG_shape_check.py
Requires NumPy. No archives, trajectories, networks, or confirmation data.
See TIRG_Goal_03_Final.md for the definitions and interpretation.
"""
import itertools as it
import math
from functools import lru_cache
import numpy as np

# From goal03r4_next/baseline.json at 2d2c700. Order here is a,c,b,b.
NOISE = np.array([.0007476619160650642, .0002236587457687685,
                  .00043839161449976796, .00043839161449976796])
P = np.array([[1,0], [1,2], [-1,-1], [-1,-1]])
TIMES = np.array([(i,j,k,l) for i,j in it.product(range(5),repeat=2)
                  for k,l in it.combinations_with_replacement(range(5),2)])
STEP = .004
MASS = 2.670105867352688
BAND = 9.

def geometry(mass, n, export=None):
    q = mass + BAND*(P*P).sum(1)
    # Each momentum is nonzero. No two of the four external momenta sum to zero.
    assert np.all(P.sum(0)==0)
    def rate(a):
        return float(mass+BAND*(a@a))
    def w(a,b):
        return float(-BAND*(a@b))
    def kernel(q0,t0,qrest,trest):
        """Integral to t0 of exp(-q0*(t0-s)) times the remaining OU covariances."""
        qrest=np.asarray(qrest)
        trest=np.asarray(trest)
        knots=sorted({t0,*(t for t in trest if t<t0)})
        def value(s):
            return math.exp(-q0*(t0-s)-np.dot(qrest,np.abs(trest-s)))/np.prod(qrest)
        integral=value(knots[0])/(q0+sum(qrest))
        for left,right in zip(knots,knots[1:]):
            slope=q0+np.dot(qrest,np.where(trest<=left,-1,1))
            h=right-left
            integral+=value(left)*(math.expm1(slope*h)/slope if slope else h)
        return integral
    @lru_cache(None)
    def three(i,j,t,u,v):
        """Coefficient of g for the three-point response after contraction with leg j."""
        a=P[i]+P[j]
        b,c=[p for r,p in enumerate(P) if r not in (i,j)]
        qa,qb,qc=map(rate,(a,b,c))
        return 2*(w(b,c)*kernel(qa,t,[qb,qc],[u,v])
                  +w(a,c)*kernel(qb,u,[qa,qc],[t,v])
                  +w(a,b)*kernel(qc,v,[qa,qb],[t,u]))
    @lru_cache(None)
    def source(i,T,readout):
        z=0.
        for j in range(4):
            if j==i: continue
            k,l=[r for r in range(4) if r not in (i,j)]
            coeff=-1. if readout else 2*w(-P[j],P[i]+P[j])
            z+=coeff*math.exp(-q[j]*abs(T[i]-T[j]))/q[j]*three(i,j,T[i],T[k],T[l])
        return z
    # Triads resulting from a drift or readout contraction with one other measured leg.
    pairs=list(it.combinations(range(4),2))
    triads=[(0,1),(0,2),(1,2),(2,3)]
    info=[]
    for i in range(4):
        for j in range(4):
            if i==j: continue
            k,l=[r for r in range(4) if r not in (i,j)]
            u=rate(P[i]+P[j])
            label=triads.index(tuple(sorted([min(i,2),min(j,2)])) if {i,j}!={2,3} else (2,3))
            info.append((i,j,k,l,u,label,2*w(-P[j],P[i]+P[j])))
    nodes,weights=np.polynomial.legendre.leggauss(n)
    def response(t):
        # Evolve the latest legs together, down to the earliest time.
        T=tuple(float(x)*STEP for x in t)
        knots=sorted(set(T))
        coeff=sum(source(i,(0.,)*4,False) for i in range(4))/sum(q)
        decay=math.exp(-np.dot(q,T))
        gg=coeff*math.exp(-np.dot(q,np.array(T)-min(T)))
        # Extra controls. A quadratic state-dependent diffusion vertex on each pair
        # and an initial third cumulant carried into one drift or readout vertex.
        contact=np.zeros(6)
        init_drift=np.zeros(4)
        init_readout=np.zeros(4)
        for m,(i,j) in enumerate(pairs):
            k,l=[r for r in range(4) if r not in (i,j)]
            contact[m]=kernel(q[i]+q[j],min(T[i],T[j]),[q[k],q[l]],[T[k],T[l]])*math.exp(-q[i]*max(0,T[i]-T[j])-q[j]*max(0,T[j]-T[i]))
        for i,j,k,l,u,r,weight in info:
            init_readout[r]-=math.exp(-q[j]*abs(T[i]-T[j])-u*T[i]-q[k]*T[k]-q[l]*T[l])/q[j]
            # e^(-q_i*(T_i-v)) at the root and C_j(v-T_j) on the contracted leg.
            # The remaining three legs propagate an arbitrary initial 3-cumulant.
            for lo,hi in [(0.,min(T[i],T[j])),(min(T[i],T[j]),T[i])]:
                if hi<=lo: continue
                slope=q[i]-u+(q[j] if lo<T[j] else -q[j])
                v0=math.exp(-q[i]*(T[i]-lo)-q[j]*abs(T[j]-lo)-u*lo-q[k]*T[k]-q[l]*T[l])/q[j]
                init_drift[r]+=weight*v0*(math.expm1((hi-lo)*slope)/slope if slope else hi-lo)
        for left,right in zip(knots,knots[1:]):
            active=[i for i in range(4) if T[i]>=right]
            for node,wt in zip(nodes,weights):
                z=float((left+right+(right-left)*node)/2)
                clipped=tuple(min(x,z) for x in T)
                damping=math.exp(-sum(q[i]*(T[i]-z) for i in active))
                gg+=wt*(right-left)/2*damping*sum(source(i,clipped,False) for i in active)
        gp=sum(source(i,T,True) for i in range(4))
        local=[]
        for i in range(4):
            j=[k for k in range(4) if k!=i]
            local.append(kernel(q[i],T[i],q[j],[T[k] for k in j]))
        # Symmetrize identical b legs, which must have equal parameters.
        noise=[contact[0],contact[1]+contact[2],contact[3]+contact[4],contact[5]]
        return [gg,gp,local[0],local[1],local[2]+local[3],decay,*noise,*init_drift,*init_readout]
    def tree(t):
        # Second expansion for general four-time assignments. Integrate the outer
        # vertex first, with unclipped times on all other external legs. Disjoint
        # two-root trees enter twice, hence half the two external contributions.
        T=np.array(t)*STEP
        points,ww=np.polynomial.legendre.leggauss(16)
        def check3(a,b,c,x,y,z):
            qa,qb,qc=map(rate,(a,b,c))
            times=np.array([x,y,z])
            rates=np.array([qa,qb,qc])
            v=np.array([2*w(b,c)/(qb*qc),2*w(a,c)/(qa*qc),2*w(a,b)/(qa*qb)])
            # Independent propagation of a 3-point coefficient as latest legs move.
            B=sum(v)/sum(rates)*math.exp(-rates@(times-min(times)))
            knots=sorted(set(times))
            for low,high in zip(knots,knots[1:]):
                mask=times>=high
                slope=sum(rates[mask])-sum(rates[~mask])
                B+=sum(v[mask])*math.exp(-rates@abs(times-low))*(math.expm1(slope*(high-low))/slope if slope else high-low)
            nested=2*w(b,c)*kernel(qa,x,[qb,qc],[y,z])
            return B,(B+nested)/2
        gg=gp=0.
        for i,j,k,l,u,r,weight in info:
            def f(z):
                x,y=check3(P[i]+P[j],P[k],P[l],z,T[k],T[l])
                return np.array([x,y])*(math.exp(-q[j]*abs(z-T[j])-q[i]*(T[i]-z))/q[j])
            gp-=f(T[i])[0]
            # All q are positive. The finite left cutoff is for a numerical test only.
            breaks=sorted({-3.,-1.,-.4,-.2,-.1,-.05,0.,*(v for v in T if v<=T[i])})
            for lo,hi in zip(breaks,breaks[1:]):
                gg+=weight*sum(b*f(.5*((hi-lo)*a+lo+hi))[1] for a,b in zip(points,ww))*(hi-lo)/2
        return np.array([gg,gp])
    keys={tuple(x):i for i,x in enumerate(TIMES)}
    rev=[keys[(4-i,4-j,4-l,4-k)] for i,j,k,l in TIMES]
    rev=np.array(rev)
    assert np.all(rev[rev]==np.arange(len(rev)))
    val=np.array([response(t) for t in TIMES])
    if n==12:
        subset=[(0,1,2,4),(4,1,0,3),(0,0,2,3),(1,2,3,3),(3,3,1,2),(1,3,0,4)]
        err=max(np.max(abs(tree(t)-val[keys[t],:2])) for t in subset)
        print('independent four-time check, max absolute difference',err)
        assert err<1e-14
    H=val-val[rev]
    assert np.max(abs(H[:,2:5].sum(1))) < 1e-14
    # Compare to independent forward generator outputs, goal03r/forward.txt.
    checks=np.array([H[keys[(j,j,0,0)],:2] for j in (1,2,4)])
    if mass==MASS:
        ref=np.array([[-4.3173285956656e-5,1.1955023922851e-4],
                      [-7.6095926891208e-5,1.9191839926122e-4],
                      [-1.160627940e-4,2.472751847e-4]])
        assert np.max(abs(checks[:2]-ref[:2])) < 1e-15 and np.max(abs(checks-ref))<1e-13
    else:
        assert mass==1.
        ref=np.array([[-6.5596528699502e-05,1.6695494666687e-04],
                      [-1.164113263e-04,2.717975333e-04]])
        assert np.max(abs(checks[:2]-ref)) < 1e-13
    def cov(a,b):
        d=abs(TIMES[:,a,None]-TIMES[None,:,b])
        return np.exp(-q[a]*d*STEP)/q[a]+NOISE[a]*(d==0)
    G=.5*cov(0,0)*cov(1,1)*(cov(2,2)*cov(3,3)+cov(2,3)*cov(3,2))
    # G is for Re(Y_a Y_c conj(Y_b) conj(Y_b)), H for forward minus reverse.
    assert np.max(abs(G[rev,:][:,rev]-G))<1.e-16
    assert np.max(abs(H[rev]+H))==0
    def project(idx,extended=False):
        # Pure second-order drive, three time-local cubic shapes, one initial transient.
        D=H[idx]
        C=G[np.ix_(idx,idx)]
        chol=np.linalg.cholesky(C)
        Y=np.linalg.solve(chol,D)
        v=Y[:,1]
        nuis=[0,2,3,4,5]+(list(range(6,H.shape[1])) if extended else [])
        nuis=[i for i in nuis if np.linalg.norm(Y[:,i])>1e-16]
        L=Y[:,nuis]/np.linalg.norm(Y[:,nuis],axis=0)
        U,S,_=np.linalg.svd(L,full_matrices=False)
        r=sum(S>1e-10)
        assert sum(S>1e-8)==r==sum(S>1e-12)
        Q=U[:,:r]
        rem=v-Q@(Q.T@v)
        frac=rem@rem/(v@v)
        if frac>1e-16:
            W=np.linalg.solve(chol.T,rem/np.linalg.norm(rem))
            assert abs(W@C@W-1)<1e-9
            assert np.max(abs(W@D[:,nuis])/np.linalg.norm(Y[:,nuis],axis=0))<1e-9
            assert abs(W@D[:,1]-np.linalg.norm(rem))<1e-10
            localrev=[list(idx).index(rev[j]) for j in idx]
            assert np.max(abs(W+W[localrev]))<1.e-6
            if extended and len(idx)==len(TIMES) and export is not None:
                np.savetxt(export, np.column_stack([TIMES,W]),delimiter=',',
                           fmt=['%d']*4+['%.17g'],header='i_a,j_c,k_b,l_b,weight',comments='')
        return np.array([len(idx),r,frac,np.linalg.norm(v),np.linalg.norm(rem)])
    dual=[keys[t] for t in [(1,1,0,0),(2,2,0,0)]]
    lag=project(dual)
    full=project(list(range(len(TIMES))))
    # The paired-time family keeps every placement, including repeated lags.
    pair=np.where((TIMES[:,0]==TIMES[:,1])&(TIMES[:,2]==TIMES[:,3]))[0]
    print('mass, nodes',mass,n,'h,2h,4h responses gg/gp',checks.tolist())
    print("Columns give size, nuisance rank, retained squared fraction, full norm and residual norm")
    print('2 lags',lag,'all paired times',project(pair),'all assignments',full)
    ext=project(list(range(len(TIMES))), True)
    print("expanded",project(pair, True),ext)
    return np.r_[full,ext]

def posterior_test():
    """Auxiliary finite example. K leaves y intact. No fitted population parameters."""
    # The time reversal swaps the two rows of each pair. Three latent states.
    m=np.ones((4,3))/12.
    d=np.array([[.43,-.17,-.20],[.20,.43,-.66]])
    h=np.array([d[0],-d[0],d[1],-d[1]])
    f=np.array([.016,-.016,-.008,.008])[:,None]
    p=m*(1+h)
    q=m*(1-h)
    assert np.allclose(p[[1,0,3,2]],q) and abs(p.sum()-1)<1e-15
    x=h.mean(1,keepdims=True)
    J=sum(p.sum(1)*np.log(p.sum(1)/q.sum(1)))
    lo=2*np.sum(m*(2*f*h-f*f))
    # A conditional kernel with eigenvalues 1, 3/4, 1/4.
    K=np.array([[.75,.25,0],[.25,.50,.25],[0,.25,.75]])
    r=h-f
    z=r.copy()
    seq=[]
    for j in range(5):
        seq.append(np.sum(m*r*z))
        z=z@K
    # p(t)=(t-3/4)(t-1/4)/[(1-3/4)(1-1/4)].
    cs=np.array([1.,-16./3,16./3])
    hankel=np.array([[seq[i+j] for i in range(3)] for j in range(3)])
    Z=sum(c*r@np.linalg.matrix_power(K,j) for j,c in enumerate(cs))
    assert np.max(abs(f+Z-x))<1.e-14
    assert abs(cs@hankel@cs-np.sum(m*Z**2))<1.e-13
    upper=lo+2*np.sum(m*Z**2)+129*np.sum(m*(f+Z)**4)
    assert lo<=J<=upper
    assert np.sum(m*(r@K@K)**2)>np.sum(m*Z**2)
    # Retaining an extra hidden constant can leave a strict gap.
    assert np.sum(m*r*r)>np.sum(m*(x-f)**2)
    print('finite example lower, exact, upper',lo,J,upper)

def budget():
    A=(2.03103100518e-8,.002343757453728)
    B=(.0000296983135809245,.005742588387861)
    W=math.log(A[1]/A[0])+2*math.log(B[1]/B[0])
    u=np.linspace(0,math.log(10),5)
    w=(u-u.mean())/sum((u-u.mean())**2)
    target=(1/6)*2/sum(abs(w))
    print('W, OLS half width, illustrative W threshold, equal ratio cap',
          W,.5*sum(abs(w))*W,target,math.exp(target/3))
    print('A,B gap budgets if current startup lower bounds stay unchanged',
          [k[0]*math.expm1(target/3) for k in (A,B)])
    assert abs(W-22.185287435337052)<1e-12
    d=.00075295877547305
    intercepts=A[1]-3.0061*d,B[1]-3.01*d
    fixed=math.log(intercepts[0]/A[0])+2*math.log(intercepts[1]/B[0])
    print('optimistic arithmetic only for d=0, intercepts and W',intercepts,fixed)
    assert abs(fixed-17.80744722473)<1e-10
    # Formula (5) only, unchanged constants; this is not a lower bound on KL.
    print('A expression at zero trial norm',2*math.exp(.094)*.011101806**2+.000045523)
    print('formal equal-amplitude orthogonal crossover at xi=1,10',
          math.log((1+10**(1/6))/2)/math.log(10))

if __name__=='__main__':
    import argparse
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--weights',help='Optional CSV for the expanded second OU reference only')
    options=cli.parse_args()
    budget()
    posterior_test()
    for mass in [1.,MASS]:
        r1=geometry(mass,6)
        r2=geometry(mass,12,options.weights if mass==MASS else None)
        assert np.max(abs(r1-r2)) < 1e-9
    print('Gaussian and finite checks passed. No inference on the interacting law.')
