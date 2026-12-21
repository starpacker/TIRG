"""Exact cone evaluation after adding Ly at grades seven and eight."""
from collect import *
up,down=bl.upward,bl.downward
def build(u):
    z=read('density_phase_lag/grids')
    h=b.high(z)
    a,m,w0=b.joint(z,h)
    A=np.zeros((7,7),dtype=object)
    M=A.copy()
    A[:6,:6]=a;M[:6,:6]=m
    p=u['prefix']
    A[6,:5]=[F(x,p['grid'])for x in p['sums']]
    fees=np.array([F(x,p['grid'])for x in p['errors']],dtype=object)
    count=0;total=err2=weighted=cross2=F()
    rates={}
    for key,rows in u['stats'].items():
        n=int(key)
        v0=A[6,6]
        for j,val,er,num,rc,wc in rows:
            assert j%2==0 and num>0 and val>=0 and er>=0
            t,d,y=freq(n,j)
            scaled=F(val,G*G)
            A[6,6]+=scaled*t/y
            weighted+=scaled*t*abs(d)/y**2
            total+=scaled
            err2+=F(er,G*G)
            count+=num
            if n in (7,8):
                r=F(rc,G*G)*t/y
                A[6,0]+=r;A[6,3]+=r
                if d<0:A[6,2]+=r
                A[6,5]+=F(wc,G*G)*t/y
                cross2+=scaled*(t/y)**2
            else:assert not rc and not wc
        rates[n]=up(A[6,6]-v0)
    for j in (0,2,3):fees[j]+=sq(cross2)*h['R_error']
    A[:6,6]=A[6,:6]
    trials=read('density_extra_freq/vectors')['inverse']+[z['inverse'],u['inverse']]
    assert all(len(x)==7959 for x in trials)
    for i,x in enumerate(trials):
        M[i,6]=M[6,i]=F(sum(a*t for a,t in zip(x,u['product'],strict=True)),Q*X*X)
    rem=sq(s.meta['entries'])*sq(weighted)/Q+sq(F(s.meta['norm2']))*(sq(count)/G+sq(total)/2**48)/Q
    residual=sq(F(sum((x*X-y*G)**2 for x,y in zip(u['rhs'],u['product'],strict=True)),(Q*G*X)**2))
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    w=np.array([*w0,(rem+residual)*sq(1/floor)],dtype=object)
    energy=sq(F(read('density_outer/combined')['normalization']['energy']))
    return A,M,w,fees,h['cross_error'],energy*sq(err2),dict(rows=count,rates=rates,norm=up(sq(total)),radius=up(sq(err2)),rhs=up(rem),residual=up(residual))
def propose(A):
    ix=[1,2,3,4,6]
    y=[0,5]
    a=np.array(A,float)
    b0=a[np.ix_(y,ix)]
    Z=np.linalg.solve(a[np.ix_(ix,ix)],-b0.T)
    s0=a[np.ix_(y,y)]+b0@Z
    t=sqrt(s0[0,0]/s0[1,1])
    coeff=[]
    for i in [-1,1]:
        p=np.zeros(7);p[y]=[1,i*t];p[ix]=Z@p[y]
        coeff.append([round(float(v)*10**10)for v in p[1:]])
    return coeff
def evaluate(u,params=None):
    A,M,w,fees,cross,action,diag=build(u)
    old=read('density_phase_lag/checked')
    if params is None:params=propose(A+M)
    limits=[];info={}
    for sign,vec in zip((-1,1),params,strict=True):
        assert len(vec)==6 and all(type(t)==int for t in vec)
        p=np.array([F(1),*[F(i,10**10)for i in vec]],dtype=object)
        t=p[5]*sign;assert t>0
        d=p@A@p
        inv=(sq(p@M@p)+abs(p)@w)**2
        fee=2*t*cross*(abs(1+p[3])+abs(p[2]))+2*abs(p[6])*(abs(p[:5])@fees)
        charge=(d+inv+fee)/(4*bl.k*t)+abs(p[6])*action/t
        assert charge>=0
        limits.append(F(old['center'][int(sign>0)])+sign*(charge+F(old['short'])))
        info[sign]=dict(direct=up(d),inverse=up(inv),cross_cost=up(fee),charge=up(charge))
    k=list(map(F,read('density_phase_time/checked')['c']['K']))
    price=F(old['remainder'])
    lag=[2*i*(v+side*price)/10**6 for i,v,side in zip(k,limits,(-1,1),strict=True)]
    assert 0<lag[0]<=lag[1]
    def pair(x):return [down(x[0]),up(x[1])]
    return dict(summary=diag,action_cost=up(action),params=params,projection=info,short=old['short'],
        static=pair(limits),remainder=up(price),H=pair(lag),conditional=True,reopen=False,gate_D=False)
if __name__=='__main__':
    dest=Path(sys.argv[1])if len(sys.argv)>1 else here
    u=json.loads(gzip.decompress((dest/'overlap.json.gz').read_bytes()))
    out=dest/'checked.json'
    ref=json.loads(out.read_bytes())if out.exists()else None
    obj=evaluate(u,ref and ref['params'])
    d=json.dumps(obj,indent=1)
    if ref:assert json.loads(d)==ref
    print(d)
