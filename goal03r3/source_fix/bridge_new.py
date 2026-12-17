"""B first moment of stopped Y using the corrected Gibbs law."""
from fractions import Fraction as F
import rebase,sys,hashlib
cal=rebase.install()
rebase.add('weighted')
import mixed
from mixed import here,np
rebase.add('weakdual/spectrum')
import conditioned
from conditioned import old,R,iv,sq,rr,static,mart_constant
from reverse import calc,capped
assert cal.c18.probability(F('.7'))<F('2e-8')
rebase.guard()

def primary():
    for line in (here/'freeze.sha256').read_text().splitlines():
        sha,f=line.split()
        data=(here/f).read_bytes()
        if f.endswith(('.py','.md')):data=data.replace(b'\r\n',b'\n')
        assert hashlib.sha256(data).hexdigest()==sha,f
    with np.load(here/'mean.npz') as a:
        assert len(set(a['sha']))==32 and all(len(str(k))==64 for k in a['sha'])
        assert np.max(np.abs(a['total']))<10*2**44*8192
        u=mixed.check(a,True)
    z=R(['1.273945','1.312916'])
    m=R('.0026')-(rr(u)+8*R('1.722529e-7'))/z
    assert m>R('.002493723')
    return m.a

def band_price(d,e,o):
    D=rr(d)
    z=iv.exp(D/32)
    ae,ao=capped(d,e,o)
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
        v=sq(64*(z**i-1)/(z-1)*(ae**2+ao**2))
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

def price(even,odd,base=None,verbose=True):
    if base is None:base=primary()
    oldprec=iv.dps
    iv.dps=43
    try:
        mstar=mart_constant(verbose)
        assert 0<mstar<R('.002248586')
        clip=R(4)**4/5**5*R('2.559')**5/8**4
        raw=rr(base)-clip*sq(R('.002307456')**2+R('.002315679')**2)-R('.000069701')
        rows=[]
        if verbose:print('D, transfer, same, band, projection, martingale, static, stopped lower',flush=True)
        for d in old.fees:
            transfer=R(old.transfers[d])/10**9
            same=old.charge(d,even,odd)
            band,paid=band_price(d,even,odd)
            z=iv.exp(rr(d)/32)
            mart=z*sq(R(56))/16*min((sq(band)*mstar).b,
                   (sq(band-paid)*mstar+sq(paid)*old.cross(mstar)).b)
            stat=static(d,even,odd)
            stop=(raw-transfer-same-stat-mart).a
            rows.append((stop,d))
            if verbose:print(d,*[float(x.b) for x in (transfer,same,band,paid,mart,stat,stop)],flush=True)
        val,d=max(rows)
        if verbose:print('best D, stopped normalized lower',d,val,flush=True)
        rebase.guard()
        return val
    finally:iv.dps=oldprec

if __name__=='__main__':
    assert len(sys.argv)==3
    price(*sys.argv[1:])
