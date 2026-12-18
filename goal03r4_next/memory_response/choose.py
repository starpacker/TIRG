"""Exploratory fixed weights for a two-stage suffix projection, not a proof."""
from design import np,minimize,D,Path
from scipy.interpolate import CubicSpline
def choose(alpha=4):
    data=np.loadtxt(Path(__file__).with_name('terminal.txt'))
    slack=CubicSpline(data[:,0],data[:,2]*1e6)
    r=np.array([.697628544,3.141107333])
    i=np.arange(1.,48)
    t=np.unique(np.r_[np.linspace(0,.99,64),np.linspace(.99,1,13)])[:,None]
    M=np.cosh(D/32)-1;N=np.sinh(D/32)
    H=np.array([[M,N],[N,M]])
    basis=np.polynomial.chebyshev.chebvander(2*i/48-1,4)
    def weights(z):
        v=np.exp([z[0],0]);v/=v@r/r.sum()
        w=np.exp(basis@z[4:-1].reshape(5,2))*i[:,None]/v
        a,b=1+np.exp(z[1:3])
        c=z[3]
        E=np.array([a+b*(np.cosh(c/2)-1),b*np.sinh(c/2)])
        return v,w,a,b,c,E
    def cons(z):
        v,w,a,b,c,E=weights(z)
        p=np.broadcast_to(1/v,(len(t),2))
        minslack=1
        for y in w:
            gap=1-p*(H@(1/y))
            minslack=min(minslack,gap.min())
            p=t*p/np.maximum(.01,gap)+1/v+(1-t)*y
        return np.r_[minslack-.01,((z[-1]-p*E)/50).flatten()]
    def score(z):
        v,w,a,b,c,E=weights(z)
        return -(1-1/b)*(slack(c)-z[-1]*r.sum()-a/(a-1)*alpha**2)/500
    x0=np.zeros(15);x0[4]=x0[5]=.6;x0[1]=-1.1;x0[2]=1.4;x0[3]=.25;x0[-1]=130
    limits=[(-4,4),(-6,5),(-4,4),(.20,.55)]+[(-3,3)]*10+[(0,1.e3)]
    def solve(x0):
        return minimize(score,x0,method='SLSQP',bounds=limits,constraints={'type':'ineq','fun':cons},options=dict(ftol=2e-7,maxiter=100))
    res=solve(x0)
    v,w,a,b,c,E=weights(res.x)
    print('relax',alpha,res.success,res.nit,np.sqrt(-res.fun*500),a,b,c,flush=True)
    limits[3]=(round(c,2),)*2
    res=solve(res.x)
    v,w,a,b,c,E=weights(res.x)
    out=[*(np.round(v*1e6).astype(int)),int(round(c*100)),int(round(a*1e6)),int(round(b*1e6))]
    print('round',alpha,res.success,res.nit,np.sqrt(-res.fun*500),out,flush=True)
    return np.r_[out,np.round(w.flatten()*1e5).astype(int)]
if __name__=='__main__':
    data=[choose(q) for q in [4,1.8,8]]
    np.savetxt(Path(__file__).with_name('split.design.tsv'),np.column_stack(data),fmt='%d',delimiter='\t')
