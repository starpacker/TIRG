"""Price the stopped B first moment with simultaneous time-form upper bounds."""
from window import F,root,rr,R,iv,sys,ticks,hull,sample
from mpmath.libmp import to_rational
from functools import lru_cache
sys.path.insert(0,str(root/'source_fix'))
import bridge_new as baseline
from bridge_new import rebase,old,sq,conditioned,cal,np,calc
import same
assert same.capped is old.capped
def num(x):
    return F(*to_rational(x._mpi_[1]))

def tangent(D,data,t):
    # The float path selects the Cauchy parameters only.
    w=np.ones((63,1))
    w[48:]=float(t)
    u=np.array([float(hull(data,t,q))**.5 for q in range(2)])
    c=np.cosh(float(D)/32)
    s=np.sinh(float(D)/32)
    C=np.array([[c,s],[s,c]])
    fq,P=same.objective()
    M=P.T@P
    r=u[None,:]/np.sqrt(w*63)
    x,z,g=np.empty_like(r),np.empty_like(r),np.empty_like(r)
    for _ in range(55):
        z[0]=0
        x[0]=r[0]
        for i in range(1,63):
            z[i]=np.sqrt(C@(x[i-1]**2))
            x[i]=z[i]+r[i]
        m=np.linalg.norm(P@x,axis=0)/fq
        f=(M@x)/m
        g[-1]=f[-1]
        for i in range(61,-1,-1):g[i]=f[i]+x[i]*(C@(g[i+1]/z[i+1]))
        new=g/w*(u/np.linalg.norm(g/np.sqrt(w),axis=0))
        if np.max(abs(new-r))<1e-13:break
        r=new
    return x,z/r

def proof(D,data,t):
    d=rr(D)/32
    c=(iv.exp(d)+iv.exp(-d))/2
    s=(iv.exp(d)-iv.exp(-d))/2
    x,y=tangent(D,data,t)
    assert (x>0).all() and (y[1:]>0).all() and (y[0]==0).all()
    tau=[[R(float(v)) for v in b] for b in x]
    ratio=[[R(float(v)) for v in b] for b in y]
    fq=[R('.002307456'),R('.002315679')]
    power=[[R(0),R(0)] for i in range(63)]
    mm=[R(0),R(0)]
    for q in range(2):
        for j in range(4):
            group=range(47+j,63,4)
            total=sum(tau[i][q] for i in group)
            mm[q]+=total**2/64
            for i in group:power[i][q]=total/(64*tau[i][q])
        mm[q]=sq(mm[q])/fq[q]
    new=[R(0),R(0)]
    kk=[[F(0),F(0)],[F(0),F(0)]]
    for i in range(62,-1,-1):
        part=[power[i][q]/mm[q]+c*new[q]+s*new[1-q] for q in range(2)]
        for q in range(2):
            b=kk[int(i>=48)]
            b[q]=max(b[q],num(part[q]*(1+ratio[i][q])))
        if i:new=[part[q]*(1+1/ratio[i][q]) for q in range(2)]
    def price(q):
        h=max(kk[0][q],kk[1][q])
        return rr(h)*hull(data,kk[1][q]/h,q)
    return sq(sum(mm[q]*fq[q]**2 for q in range(2))*sum(price(q) for q in range(2))).b

def radius(d,data):
    z=iv.exp(rr(d)/32)
    pre=(z**48-1)/(z-1)
    @lru_cache(None)
    def r(i):
        assert 48<=i<=64
        p=i-48
        if p==0:return sq(pre*sum(hull(data,F(0),q) for q in range(2))).b
        a,b=pre*z**p,(z**p-1)/(z-1)
        vals=[]
        # The recurrence couples sectors, so each candidate uses a common t.
        for t in (*ticks[1:],*map(F,('.18','.25','.35','.45','.6','.75','.9'))):
            vals.append(sq((a+b/rr(t))*sum(hull(data,t,q) for q in range(2))).b)
        return min(vals)
    return r

def static_price(d,radius):
    z=iv.exp(rr(d)/32)
    total=R(0)
    for j,r,H,K in old.costs():
        for n in range(48,64,4):
            i=n+r+1
            cheap=K/R('.69')**R('.25')
            total+=min((k*cheap+w*H).b for k,w in conditioned.conditional(i,z,radius(i),j-r-1))
    return total.b

def band_price(d,radius):
    D=rr(d)
    z=iv.exp(D/32)
    norms=calc()
    p0=sq(R('.008767')/2)
    mu=rr(cal.mu)
    var=64**2*R('2.413e-7')
    mf=mu/32+z*(mu**2+var)/2048
    sf=z*sq(var)/32
    t={};delta0={};jump={};gain={}
    rg=R('.145')
    tail=R('.0004')*123*125*iv.exp(-R('.246')*250)*R('.508')**(-R(127)/2)
    assert tail<R('5.73e-8')
    gf=sq(1+R('3.36944')/2)
    w=R('.051')
    drive={};drift={};reject={};psi={}
    for i in range(48,64):
        E,O0,W,Z,t[i],m2,m4,R0,O,high=norms[i]
        v=radius(i)
        de=E+v
        do=O0+v
        assert de<R('.8')
        delta0[i]=Z+v
        jump[i]=mf+2*de*sf+(sq(m2*mf+sq(m4)*sf)+sq(z-1)*(R0+v))**2
        mu_u=conditioned.moments(i)[-1]
        for chi2,_,cost in conditioned.pieces(i):
            p2=conditioned.m(chi2,mu_u)
            p4=conditioned.m(conditioned.sqpoly(chi2),mu_u)
            jump[i]=min(jump[i].b,(mf+2*de*sf+(sq(p2*mf+sq(p4)*sf)+sq(z-1)*(cost+v))**2).b)
        u=sq(jump[i])
        loss=sq(25*R('2e-8')+tail)*sq(1+de**2)
        drive[i]=R('2.2808')-R('.3044')*de-loss
        drift[i]=min((gf*do).b,(high+gf*(O+v)).b)
        reject[i]=rg*(do+u)
        psi[i]=w*do
        gain[i]=(R('2.2808')*(1-p0-de*p0)-R('.3044')*(p0+de)-loss
                 -min((do*gf).b,(drift[i]+rg*do).b)-2*psi[i]
                 -u*sq((rg+2*w)**2+25*R('.008767')+tail))/1000
    band=sum(jump[i] for i in range(48,63))+delta0[48]**2-2*t[48]*sum(gain[i] for i in range(48,63))
    assert band>0
    c=sq(R('.0005'))
    beta=[max(R(0),(c*(drive[i]-drift[i]-drift[i+1]-2*reject[i]-4*psi[i+1])).a)
          for i in range(48,63)]
    paid=sum(x**2 for x in beta)
    assert paid<band
    return band,paid

times=tuple(map(F,('.125','.2','.3','.4','.5','.6','.7','.8','.9','1')))
def price(forms,base,compare=False):
    iv.dps=43
    mstar=baseline.mart_constant(True)
    assert 0<mstar<R('.002248586')
    clip=R(4)**4/5**5*R('2.559')**5/8**4
    raw=rr(base)-clip*sq(R('.002307456')**2+R('.002315679')**2)-R('.000069701')
    rows=[]
    print('D optimal weight, transfer, same, band, paid, martingale, static, stopped lower',flush=True)
    for d in old.fees:
        data=forms.charge(same.capped(d,0,0))
        transfer=R(old.transfers[d])/10**9
        cost,t=min((proof(d,data,t),t) for t in times)
        radius_d=radius(d,data)
        band,paid=band_price(d,radius_d)
        z=iv.exp(rr(d)/32)
        mart=z*sq(R(56))/16*min((sq(band)*mstar).b,
                 (sq(band-paid)*mstar+sq(paid)*old.cross(mstar)).b)
        stat=static_price(d,radius_d)
        stop=(raw-transfer-cost-stat-mart).a
        rows.append((stop,d))
        print(d,t,*[float(x.b) for x in (transfer,cost,band,paid,mart,stat,stop)],flush=True)
        if compare:
            e,o=forms.pole(F(1))
            bx,px=baseline.band_price(d,e,o)
            assert cost < old.charge(d,e,o)+R('1e-12')
            assert band < bx+R('1e-12') and paid>px-R('1e-12')
            assert stat < baseline.static(d,e,o)+R('1e-12')
    val,d=max(rows)
    print('best D, stopped normalized lower',d,val,flush=True)
    rebase.guard()
    return val
if __name__=='__main__':
    assert sys.argv[1:]==['--test']
    print('SYNTHETIC ONLY')
    price(sample(),F('.00249'),True)
