"""Allocate the true stationary energy as a function of frequency and source support."""
import sys
from pathlib import Path
site=Path(__file__).resolve().parent
sys.path.insert(0,str(site.parent/'density_hist_extend'))
from data import *
from functools import cache
k0=k
B0=F('43.27802432937124')
def param(n):
    c=F(n,1000)
    assert B0/144<=c<=k0
    return c
def price(c,nu,preserve=True):
    if nu<144:return d+(k0-c)*(nu-144)
    if preserve:return d+(k0-c)*((1+alpha)*nu-144)
    return 144*c-B0+(1-eta-c)*nu
def baseline(c,work):
    terms=json.loads(gzip.decompress((work/'polar.json.gz').read_bytes()))
    mult=(2*(c-k0)*D**2)/terms['grid']
    assert mult.denominator==1 and mult<=0
    adj=int(mult)
    rhs=[p+adj*t for p,t in zip(base.reference()[0],terms['tg'],strict=True)]
    err=[q-adj*t for q,t in zip(base.reference()[1],terms['error'],strict=True)]
    direct=F(base.B0['raw'])+4*(c-k0)*F(terms['C'])
    return direct,rhs,err
def tails(w,cam,dr):
    prior=read('density_hist_sign/checked')[cam][dr]
    seven=read('density_hist_seven/'+cam)[dr]['nums']
    rows=json.loads(gzip.decompress((w/(cam+'.json.gz')).read_bytes()))
    caps=read('density_hist_scale/census')['caps']
    assert caps==[20,18,18,18,16,16]
    a=Counter();b=Counter()
    j=3*int(dr=='minus')
    for h,o,*vals in rows:
        if len(h)==14:continue
        n=len(h)//2
        w0=(48//o)*prod(factorial(t) for t in Counter(bytes.fromhex(h)).values())
        x,e,u=vals[j:j+3]
        b[n]+=w0*u*u
        a[n]+=w0*max(0,abs(x)-e)**2
    sealed={}
    for n in range(8,13):
        v=F(prior['high_signed'][n-8])-F(a[n],3*10**36)
        t=F(prior['high_envelope'][n-8])-F(b[n],3*10**36)
        assert min(v,t)>=0
        sealed[n]=[v,t]
    return seven,sealed,caps
def outside(c,clip):
    seven,sealed,caps=clip
    fee=F()
    for j,z in enumerate(seven):
        if 2*j<=caps[0]:continue
        nu=F(1487*7,500)+18*j
        fee+=F(z,3*10**36)/price(c,nu)
    cost={7:fee}
    for n,(v,t)in sealed.items():
        nu=F(1487*n,500)+9*(caps[n-7]+2)
        cost[n]=min(v,t)/price(c,nu,n==8)
    return cost
def system(w,space):
    from scipy.sparse import coo_matrix
    from scipy.linalg.lapack import dpotrf
    from scipy.linalg import cho_solve
    from scipy.sparse.linalg import LinearOperator,cg
    sys.path.insert(0,str(home.parent/'density_outer'))
    import signed as s
    M=np.empty((7959,7959),dtype='d',order='F')
    mat=s.matrix(space)
    for i in range(0,len(mat),64):M[i:i+64]=mat[i:i+64]
    del mat
    M/=P
    C,info=dpotrf(M,lower=1,clean=0,overwrite_a=1)
    assert info==0 and np.shares_memory(C,M)
    E=edges(w);T=setting(w)
    A=coo_matrix((E['f2']/P,(E['f0'],E['f1'])),shape=(len(T),7959)).tocsr()
    def solve(z):return cho_solve((C,True),z,check_finite=False)
    dd=T[:,0]/500;rt=np.sqrt(abs(dd))
    dp=dd+float(alpha)*np.where(dd>0,144+dd,0)
    wt=dp/rt
    metric=dp/abs(dd)
    def prepare(c):
        total,rhs,_=baseline(c,w)
        u=np.array(rhs,float)/(P*D*D)
        z=T[:,1]/Y+A@solve(u)
        h=float(d)+float(k0-c)*(dp)
        assert h.min()>0
        a=float(c)/h
        q=metric+a*wt**2
        H=LinearOperator((len(z),len(z)),lambda x:q*x+A@solve(A.T@x),dtype='d')
        pre=LinearOperator(H.shape,lambda x:x/(q+np.where(dd<0,1.001,.01)),dtype='d')
        def call(v):
            x,i=cg(H,v,M=pre,atol=1e-12,rtol=1e-9,maxiter=50)
            assert not i
            return x
        sol=call(z)
        top=float(total)+u@solve(u)-z@sol
        def offer(t,g,r):
            T=-a*wt*g
            y1=call(T)
            bot=g@(a*g)+float(c*r)-T@y1
            tau=(top/bot)**.5
            y=-sol-tau*y1
            x=solve(u+A.T@y)
            val=float(t)+(top/tau-z@y1)/(2*float(c))
            assert np.max(np.abs(x))<9 and tau>0
            trial=np.r_[np.rint(y*D),np.rint(x*10**18),np.rint(tau*D)].astype('<i8')
            return val,trial
        print('coercivity',c,round(top,6),flush=True)
        return offer
    return prepare
if __name__=='__main__':
    w,b=map(Path,sys.argv[1:3])
    cams=sys.argv[3]
    f=system(w,b)
    levels=[int(v)for v in sys.argv[4].split(',')]
    pool={}
    for cam,dr in records():
        if cam not in cams:continue
        t,_,_,m=target(w,cam,dr)
        pool[cam,dr]=(t,m[:,0]/FG,tails(w,cam,dr))
    for n in levels:
        c=param(n)
        q=f(c)
        for (cam,dr),(t,g,clip)in pool.items():
            r=sum(outside(c,clip).values())
            val,z=q(t,g,r)
            print(n,cam,dr,'price',val,'rem',float(r),flush=True)
            if '--save'in sys.argv:
                with (w/(str(n)+cam+dr+'.gz')).open('xb')as a:a.write(gzip.compress(z.tobytes(),mtime=0))
