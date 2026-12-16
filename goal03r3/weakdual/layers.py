"""Sharper Pólya/isoperimetric integration on the already tested columns."""
from transport import qfun,binomial,grids,ranks,F,D,localcontext,lru_cache,np
from math import ceil
STEP=1000
P=10**11
W=10**7
R=128
QMAX=8*STEP

@lru_cache(None)
def normal():
    """Lower table for Phi(i/STEP) by left and right rectangles."""
    with localcontext() as c:
        c.prec=55
        pi=D('3.141592653589793238462643383279502884197169399375105820974944592307816406286')
        phi=[(-D(i*i)/(2*STEP*STEP)).exp()/(2*pi).sqrt() for i in range(QMAX+1)]
        table=np.empty(2*QMAX+1,dtype=np.int64)
        below=D(0)
        above=phi[-1]/8
        for i in range(QMAX,-1,-1):
            if i<QMAX:
                below+=phi[i+1]/STEP
                above+=phi[i]/STEP
            table[QMAX-i]=int((below-D('1e-35'))*P)
            table[QMAX+i]=int((1-above-D('1e-35'))*P)
        # Clipping an argument below -8 to -8 must give zero.
        assert table[0]==0 and table[-1]<=P and (np.diff(table)>=0).all()
        return table
@lru_cache(None)
def weights(b):
    """Downward integer weights on intervals [k/R,(k+1)/R]."""
    with localcontext() as c:
        c.prec=58
        y=[(-D(b)**2*(D(i)/R)**2).exp() for i in range(R+1)]+[D(0)]
        w=np.array([int((u-v-D('1e-40'))*W) for u,v in zip(y,y[1:])],np.int64)
        assert min(w)>=0 and w.sum()<=W
        return w

def scalar_curve(curve):
    # Store upper m and upper tail p, coarsened outward. Any subset is valid.
    m=[];p=[]
    for x,y in curve:
        if y>F(1,2) or x>10:continue
        if m and y*P*10>9*p[-1]:continue
        m.append(ceil(x*STEP));p.append(ceil(y*P))
    assert len(m)>0
    return np.array(m,np.int64),np.array(p,np.int64)
def optimize(t,bs,curve=None,supp=False):
    """Integer bisection on x=-q for the strict bound G(-x)>u."""
    table=normal()
    n=len(bs)
    t=int(STEP*t)
    k=np.arange(R+1,dtype=np.int64)
    score=(t*k//R)[:,None]
    prob=np.zeros(1,np.int64)
    if curve is not None:
        m,prob=scalar_curve(curve)
        score=(t*k[:,None]-(R-k[:,None])*m[None,:])//R
        score=np.where(score>=0,score,-QMAX)
    gate=np.stack([weights(float(b)) for b in bs])
    assert np.all(gate.sum(1)<=W)
    floor=F('.908') if supp else F(1)
    limits=np.array([ceil(F(binomial(int(r),18 if supp else 17))*P*W/floor) for r in ranks],np.int64)
    def expansion(z):
        # z is a vector of size n*len(ranks). The last layer has no m loss.
        q=(QMAX-z[:,None,None])+score[None,:,:]
        v=table[q.clip(0,2*QMAX)]
        if curve is not None:
            v=np.maximum((v-prob[None,None,:]).max(2),0)
            v[:,-1]=table[(QMAX+t-z).clip(0,2*QMAX)]
        else:v=v[:,:,0]
        return ((v.reshape(len(ranks),n,R+1)*gate[None,:,:]).sum(2,dtype=np.int64)>limits[:,None]).ravel()
    lo=np.zeros(n*len(ranks),np.int64)
    hi=np.full_like(lo,12000)
    while (hi-lo).max()>1:
        mid=(lo+hi)//2
        good=expansion(mid)
        lo=np.where(good,mid,lo)
        hi=np.where(good,hi,mid)
    assert np.all(expansion(lo))
    return lo.reshape(len(ranks),n)
def layers(curve=None,supp=False):
    out=np.zeros((len(ranks),len(grids)),np.int64)
    for t in sorted(set(grids[:,0])):
        mask=grids[:,0]==t
        out[:,mask]=optimize(float(t),grids[mask,1],curve,supp)
    return out
@lru_cache(None)
def probability(x):return qfun(F(int(x),STEP))[1]
if __name__=='__main__':
    demo=[(F('.33')+F(i,8),F(1,10**(5+i//2))) for i in range(40)]
    for curve in (None,demo):
        for t in [1.,2.,4.,6.]:
            b=grids[grids[:,0]==t,1]
            tab=optimize(t,b,curve)
            print('shift',curve is not None,t,'b',b,'new q',tab[0]/STEP)
