"""Cost and arithmetic screens on auxiliary design inputs only."""
from pilot import Gate,Q,np,time,GRID,W
def weigh(g,x):
    t=time.perf_counter()
    y=g.cut(x,np.zeros(len(x)))
    d,j=g.run(x)
    print('whole(s)',time.perf_counter()-t, 'A price quantiles',np.quantile(y,[0,.5,.9,.99,.999,1]),flush=True)
    print('limits',np.min(d,0),np.max(d,0),flush=True)
    print('unresolved',np.sum((j<0).any(1)),flush=True)
    return d,j

def check(g,n=8,size=16384):
    ng=0
    u=np.random.default_rng(28387623468)
    first=second=third=0
    t=time.perf_counter()
    for i in range(n):
        x=u.standard_normal((size,123))/np.sqrt(Q+.6)
        y=g.cut(x,u.uniform(0.,11.5,size))
        first+=int((y==-1).sum());second+=int((y==-2).sum())
        k=x[y>=0]
        if not len(k):continue
        d,j=g.run(k,high=True)
        third+=len(k)
        mask=(j<0).any(1)
        ng+=int(mask.sum())
        if mask.any():print('marked guard',d[mask][:3])
    print('cut',first,second,third,ng,'seconds',time.perf_counter()-t,flush=True)
if __name__=='__main__':
    g=Gate(15)
    try:
        check(g)
        x=np.random.default_rng(92840126768947).standard_normal((4096,123))/np.sqrt(Q+.6)
        weigh(g,x)
    finally:g.close()
