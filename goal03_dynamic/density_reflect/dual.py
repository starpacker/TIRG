"""One energy radius for every nonconstant reflected output including low ranks."""
from pathlib import Path
import importlib.util,sys,json
from fractions import Fraction as F
from functools import cache
here=Path(__file__).resolve().parent
def load(name,fn):
    spec=importlib.util.spec_from_file_location(name,here.parent/fn)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod
assert __debug__
if __name__=='__main__' and '--small'in sys.argv:
    u=load('ext_project','density_extra_freq/project.py')
    u.root=u.r.root
    u.upward=u.up
else:
    u=load('fenchel_charge','density_fenchel/charge.py')
np,k,alpha,root,up=u.np,u.k,u.alpha,u.root,u.upward
def small():
    p=u
    r=p.r
    assert (k,alpha)==(r.k,r.alpha)
    H,g,l,a,w=r.low()
    j=list(p.raw1())
    assert len(j)==len(H)==len(l)==len(a)==len(w)
    mats={i:np.zeros((5,5),dtype=object)for i in range(1,6)}
    for h,R,G,wt,J in zip(H,l,a,w,j):
        n=len(h)
        if not n:continue
        L=F(r.c.rate(h),500)
        if L<144:
            z=[2*k*G,F(),-R/(alpha*L),F(),F()]
        else:
            assert L>144
            d=r.metric(L)
            z=[2*k*G+R/d,F(),F(),(R+(2*(1-r.eta)*L-2*r.b)*G)/d,J/d]
        # z combines 2 k g with H^{-1}Y0 / alpha.
        for i,x in enumerate(z):
            if x:
                for b,y in enumerate(z):
                    if y:mats[n][i,b]+=x*y*L/wt
    # Round each entry to the nearest outward endpoints. Upper protection
    # by 5 grid units on the diagonal covers spectral norm of roundoff.
    grid=10**23
    return dict(grid=grid,table={str(i):[[int(z*grid//1)for z in row]for row in t]for i,t in mats.items()})
@cache
def baseline():
    co=json.loads((here/'small.json').read_bytes())
    V,M,eps,_,_,_,P,_,_=u.assemble()
    p={i:m[:5,:5] for i,m in P.items()}
    for i,t in co['table'].items():
        m=np.array([[F(z,co['grid'])for z in a]for a in t],dtype=object)
        p[int(i)]=m+np.eye(5,dtype=object)*F(5,co['grid'])
    for i in (11,12):p[i]=np.zeros((5,5),dtype=object)
    return V[:5,:5],M[:5,:5],eps[:5],p
def price(N,params=None):
    """N[1] through N[12] are nonconstant H^-1 bounds. Missing entries assert zero.
    Returns upper of |mu F|, assuming F has no constant term."""
    V,M,eps,P=baseline()
    assert set(N)<=set(P)
    N={i:F(v) for i,v in N.items()}
    assert all(z>=0 for z in N.values())
    size=sum(t*t for t in N.values())
    if not size:return dict(total='0')
    if params is None:
        A=np.array(V+M,float)
        mats={i:np.array(t,float)for i,t in P.items()if i in N and i<=8}
        def objective(y):
            w=np.r_[1.,y]
            return (max(1e-30,w@A@w)*float(size/alpha))**.5+sum(float(N[i])*max(0,w@m@w)**.5 for i,m in mats.items())
        y=u.minimize(objective,[-.49,-.08,-.09,.08],method='BFGS',tol=1e-10).x
        params=[round(float(x)*10**10) for x in y]
    assert len(params)==4 and all(type(t)is int for t in params)
    z=np.array([F(1),*[F(t,10**10)for t in params]],dtype=object)
    direct=z@V@z
    inv=(root(z@M@z)+np.abs(z)@eps)**2
    assert direct+inv>0
    offsets={i:(root(z@P[i]@z)/(2*k)if i<=8 else F())for i in range(1,13)}
    common=root((direct+inv)/alpha)/(2*k)
    return dict(params=params,negative=up(root(size)),direct=up(direct),inverse=up(inv),
        common_rate=up(common),offsets={str(i):up(v)for i,v in offsets.items()},
        total=up(common*root(size)+sum(offsets[i]*x for i,x in N.items())))
def screen(key='40',old=None):
    W=json.loads((here/'extended.json').read_bytes())
    from collections import Counter
    costs={}
    for m,t in W.items():
        K=2*round((int(m)*int(key)-(int(m)+1)*2.974)/18)
        costs[int(m)]=Counter({int(n):F(x[str(K)]['upper'])for n,x in t.items()})
    costs['joint']=sum(costs.values(),Counter())
    return {str(i):price(t,old[str(i)]['params']if old else None)for i,t in costs.items()}
if __name__=='__main__':
    import subprocess
    target=here/'small.json'
    path=here/'price.json'
    if '--small'in sys.argv:
        print(json.dumps(small()))
        sys.exit()
    def getsmall():
        return json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8',__file__,'--small']))
    if '--store'in sys.argv:
        tab=getsmall()
        with target.open('x',encoding='ascii')as f:json.dump(tab,f,separators=(',',':'));f.write('\n')
        bill={tag:screen(tag)for tag in ['30','40','50']}
        with path.open('x',encoding='ascii')as f:json.dump(bill,f,indent=1);f.write('\n')
    else:
        if '--quick'not in sys.argv:assert getsmall()==json.loads(target.read_bytes())
        old=json.loads(path.read_bytes())
        bill={tag:screen(tag,tab)for tag,tab in old.items()}
        assert old==bill
    for tag,tab in bill.items():print(tag,{i:x['total'] for i,x in tab.items()})
