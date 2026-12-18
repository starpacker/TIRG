"""Re-evaluate every static row using the exact vertex / endpoint choice.
Same sample and same pre-specified maximum as the frozen local test.
"""
from testing import *
import adapt,importlib.util
spec=importlib.util.spec_from_file_location('static_integral',here/'static.py')
static=importlib.util.module_from_spec(spec)
spec.loader.exec_module(static)
from itertools import combinations
def envelope(G,k1,k2):
    def exact(b,s):
        z=np.abs(s)
        # Endpoint dominates a convex quadratic. For a concave one
        # the stationary point is interior iff 0<=z<-b.
        x=np.ones_like(z)
        np.divide(z,-b,out=x,where=z < -b)
        return x*(2*z+x*b)
    out=np.zeros(len(G))
    for i,j in combinations(range(4,8),2):
        q=G[:,:4,:4]
        m=G[:,:4,i]-G[:,:4,j]
        n=G[:,i,i]+G[:,j,j]-2*G[:,i,j]
        center=q[:,0,0]
        edge=np.abs(m[:,1:])
        b=np.abs(q[:,1:,1:]).sum(2)
        rows=[]
        for ratio in (.25,.5,1.,2.):
            d=(b+ratio*edge)-k2/3
            e=n+edge.sum(1)/ratio-2*k1
            rows.append(center+np.sum(exact(d,q[:,0,1:]),1)+exact(e,m[:,0]))
        out=np.maximum(out,np.minimum.reduce(rows))
    return out
def check():
    from quad import bound
    G=np.zeros((3,8,8))
    G[:,1,1]=.01
    G[:,0,0]=.0001
    G[:,0,1]=G[:,1,0]=[0.,1.e-24,1.e-14]
    old=bound(G,.008,.001)
    new=envelope(G,.008,.001)
    print('convex stationary degeneracy',old,new,flush=True)
    assert np.all(new>.009) and old[0]<.0002
    assert old[2]==new[2]
def replay(mode,threads):
    check()
    adapt.bound=envelope
    if mode=='check':return run('static_exact',None,static.count,mode,None,8)
    fn=prepare()
    try:
        with static.ThreadPoolExecutor(threads) as pool:
            d=Path(tempfile.gettempdir())/'tirg_gauge_frozen'/'static_exact'
            jobs={j:pool.submit(static.part,j,fn) for j in range(static.count)
                  if not(mode=='formal' and (d/('%05d.json'%j)).is_file())}
            return run('static_exact',lambda j,f:f[j].result(),static.count,mode,jobs,4)
    finally:fn[0]()
def compare():
    a=[json.loads(row) for row in (here/'static_partial.jsonl').read_text().splitlines()]
    b=replay('check',1)
    changes=[x['j'] for x in a if (x['total'],x['sha256'])!=(b[x['j']]['total'],b[x['j']]['sha256'])]
    print('blocks with different integer data',changes,flush=True)
    assert len(a)==119 and len(b)==512
if __name__=='__main__':
    if sys.argv[1]=='compare':compare()
    elif sys.argv[1]=='unit':check()
    else:replay(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 4)
