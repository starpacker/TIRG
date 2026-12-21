"""Finite original central difference under the physical stationary law."""
from compact import *
sys.path.insert(0,str(here_t.parent/'density_odd_audit'))
import verify as alt
assert Path(alt.__file__)==here_t.parent/'density_odd_audit'/'verify.py'
sys.path.insert(0,str(here_t.parent/'density_odd_center'))
import lag as old
assert Path(old.__file__)==here_t.parent/'density_odd_center'/'lag.py'
root=alt.root
def shell_norm(tag):
    g=fh.read('density_gradient_cost/checked')
    return {n:2*sum(root(F(col[tag]['moments'][str(2*n)]),n) for col in g.values())for n in range(1,33)}
def transfer(tag,field):
    d=shell_norm(tag)
    b,c=F(field['gaussian4']),F(field['gaussian8'])
    # Under gamma bound E[|field|^2 |derivative|^2] by Cauchy.
    # For its second moment use conjugate exponents m/(m-2), m/2.
    # The norm of |field|^4 interpolates between L^1 and L^2.
    def charge(m):
        return root(root(c*c*b**(m-4),m))*d[m]
    extra,m=min((charge(m),m) for m in range(4,17))
    return root(root(b)*d[2]+sigma*extra),m
def corrections():
    g=fh.read('density_gradient_cost/checked')
    nP=root(2*sum(F(col['P']['L4'])**2 for col in g.values()))
    c0=F(fh.read('density_prefix/flux')['mean'])
    u=F(fh.read('density_prefix_joint/checked')['energy_mean'])
    assert c0<u
    u4=root(F(fh.read('density_prefix/tail')['delta'])+c0*(2*u-c0),4)
    x,m=transfer('G',fh.read('density_hodge_second/checked')['P'])
    y,n=transfer('P',fh.read('density_hodge_second/first')['C'])
    return x+y+u4*nP,m,n
def rows():
    for k in ow.camera:
        with gzip.open(here_t/(str(K[k])+'.json.gz'),'rt',encoding='ascii')as f:r=json.load(f)
        assert r['base']==evaluate(r['bins'])
        assert r['linear']==fh.read('density_odd_center/signed1')['rows'][str(K[k])]['c']
        yield r
def dual():
    x=0
    for k in ow.camera:
        with gzip.open(here_t/('dual'+str(K[k])+'.json.gz'),'rt',encoding='ascii')as f:y=json.load(f)
        assert evaluate(y['bins'])==y['base']
        x+=2*F(y['base']['mu2'])
    gp=root(2*sum(F(v['P']['L4'])**2 for v in fh.read('density_gradient_cost/checked').values()))
    return root(x)+2*gp*F(fh.read('density_hodge_second/checked')['P']['L4'])
def exact():
    Y=list(rows())
    n4=root(2*sum(F(x['N']['L4'])**2 for x in Y))
    def norms(i):
        def m(z):
            r=z['N']['moments']
            return root(F(r[str(i)])+sigma*root(F(r[str(2*i)])),i)
        return root(2*sum(m(x)**2 for x in Y))
    N={i:norms(i)for i in range(6,33,2)}
    M=list(map(F,fh.read('density_odd_center/lag1')['L'].values()))
    raw=fh.read('density_odd_center/lag')['1']
    assert alt.costs('1')==fh.read('density_odd_audit/checked')['1']
    w=F(raw['W4'])
    base=root(2*sum(F(x['base']['mu2'])for x in Y))
    pay=n4*F(fh.read('density_hodge_second/checked')['P']['L4'])
    tau=F(fh.read('density_hodge_product/checked')['Q'])
    shell=fh.read('density_history_shell/joint')['norm']
    a=(F(shell['Z'])+F(shell['Q2']))/2
    assert a<tau
    qp=min(q[k]for k in ow.camera)
    r=qp/250
    lo,hi=expon(r)
    e=(1-lo)/r
    area=(r-1+hi)/(250*r*r)
    z,m,n=corrections()
    j=dual();assert j<z
    explicit=area*j
    assert explicit<=F(raw['explicit'])
    motion=F(raw['motion'])
    pad=F(raw['pad'])
    q4=X4()+F(shell['K8'])*F(shell['P8'])*root(F(1,2))
    def interp(p):
        return root(tau**(p-4)*q4**4,p)
    def Gmu(p):
        def row(y):
            return root(F(y[str(p)])+sigma*root(F(y[str(2*p)])),p)
        return root(2*sum(row(v['G']['moments'])**2 for v in fh.read('density_gradient_cost/checked').values()))
    nq,pn=min((interp(p)*value,p)for p,value in N.items())
    gq,pg=min((interp(p)*Gmu(p),p)for p in N)
    first=base+pay+motion+explicit+pad+(nq+area*gq)/2
    zcap=F(shell['Z'])
    AH=root(tau*tau-a*a)
    ZH=root(tau*tau-zcap*zcap)
    ms=[alt.tilted(M,i)for i in range(24,51)]
    gs=[(F(n*n),old.tail(F(n*n),alt.g))for n in range(10,111)]
    def test(b):
        # If s>b+eta*a, then the tested norm exceeds b.
        def opt(T):return min((root(i+j*(w/b)**2),i,j)for i,j in T)
        f,l,d=opt(ms);u,t,j=opt(gs)
        nc,p=min((v*root((w/b)**4,i),i)for i,v in N.items())
        # First maximize visible A_* norm up to (z+L)/2, then visible Z norm z.
        # Lower square roots are required only in this monotonicity check.
        assert e>=f*a/sq(tau*tau-a*a,False)+nc*zcap/sq(tau*tau-zcap*zcap,False)
        grad=tau*area*u/2
        rhs=first+AH*f+ZH*nc/2+grad
        return rhs,dict(M_clip=l,M_tail=d,G_clip=t,G_tail=j,M_cost=AH*f,N_cost=ZH*nc/2,
                        N_order=p,N_high=N[p],gradient=grad)
    lower,upper=first,F('.05')
    for _ in range(26):
        mid=(lower+upper)/2
        if test(mid)[0]<=mid:upper=mid
        else:lower=mid
    rhs,book=test(upper)
    assert rhs<=upper
    s=upper+e*a
    h=F(fh.read('density_tri_velocity/tight')['lower'])
    u=F(fmt(s*s))
    return {i:fmt(x)for i,x in dict(first=first,base=base,N4=n4,NP=pay,T=tau,a=a,weight=e,triangle=area,
        W4=w,explicit=explicit,dual=j,raw_grad=z,M1=m,M2=n,motion=motion,pad=pad,Q4=q4,
        NQ=nq/2,pN=pn,GQ=area*gq/2,pG=pg,**book,
        trial=upper,test=rhs,outer=e*a,S=s,A_upper=u).items()}|dict(B_lower=str(h),ratio_lower=fmt(h/u,False))
if __name__=='__main__':
    y=exact();p=here_t/'checked.json'
    print(json.dumps(y,indent=1))
    if '--store'in sys.argv:
        with p.open('x')as t:json.dump(y,t,indent=1);t.write('\n')
    elif p.is_file():assert json.loads(p.read_bytes())==y
