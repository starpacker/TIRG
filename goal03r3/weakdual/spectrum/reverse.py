"""All Y transfer, single-step reverse innovations, static zero-mode projection.
Inputs are T4 residual RMS, even then odd, before adding cap fees.
Output is E_* Y lower. Keep the true-law hit transfer and raw second separate.
"""
from pathlib import Path
from fractions import Fraction as F
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from same import iv,R,sq,rr,charge,capped,fees
from columns import calc

transfers={'.7':66537,'.8':43254,'.9':29250,'1':20328,'1.3':7567,'1.7':2563,'2':1938}
assert list(fees)==list(transfers)

def leg(i,j,r):
    a=[1-F('.000975')*(q+F('1.67')) for q in (10,19,46)]
    b=[a[k-1]*a[(k+1)%3] for k in range(3)]
    t=[x**4-y**4 for x,y in zip(a,b)]
    c0=F('-.115')
    c=[c0,(F('.92')*t[2]-c0*t[0])/t[1],F('-.92')]
    assert sum(x*y for x,y in zip(c,t))==0
    return [rr(abs(c[i])*x**(3-j)*y**r) for x,y in ((a[i],b[i]),(b[i],a[i]))]

def costs():
    d4=list(map(R,['.474314','.455066','.435090']))
    g4=list(map(R,['.549428','.549526','.550011']))
    d04=list(map(R,['.442078','.437598','.431617']))
    g04=list(map(R,['.549408','.549471','.549678']))
    g2=list(map(R,['.069011','.084499','.119186']))
    g02=list(map(R,['.060006','.072495','.094867']))
    for j in range(1,4):
        for r in range(j):
            a,b=R(0),R(0)
            for i in range(3):
                C,E=leg(i,j,r)
                a+=C*g04[i]*d4[i]+E*d04[i]*g4[i]
                b+=C*g02[i]*d4[i]+E*d04[i]*g2[i]
            yield j,r,a/16000,b*R('.69')**R('.25')/16000

def cross(m):
    # Weighted RMS of unaccepted mean displacement, and resulting
    # price of the reverse zero-axis score. See lag/proof.md.
    b=R('39.15')
    q=R('41.47')
    u=sq(R('.002'))
    t=R('.001')*q*q/sq(R(3))
    h4=sq(sum((leg(k,3,0)[0]*R('.475'))**2 for k in range(3))/12)
    lag=t+u*(R(5)/3)**R('.25')*b
    extra=(b*R('.103204')+(2*lag+t/2)*h4)/1000
    return u*R('.051')*(3*m+extra)

def price0(d,e,o):
    D=rr(d)
    z=iv.exp(D/32)
    ae,ao=capped(d,e,o)
    norms=calc()
    p0=sq(R('.008767')/2)
    mu=R('.11046')
    var=64**2*R('2.413e-7')
    mf=mu/32+z*(mu**2+var)/2048
    sf=z*sq(var)/32
    t={};delta={};delta0={};jump={};gain={}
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
        delta[i]=W+v
        delta0[i]=Z+v
        jump[i]=mf+2*de*sf+(sq(m2*mf+sq(m4)*sf)+sq(z-1)*(R0+v))**2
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
    m=R('.002248586')
    mart=z*sq(R(56))/16*min((sq(band)*m).b,(sq(band-paid)*m+sq(paid)*cross(m)).b)
    static=R(0)
    for j,r,a,b in costs():
        for n in range(48,64,4):
            i=n+r+1
            extra=sum(jump[k] for k in range(i,n+j))
            if j-r-1==2:extra+=(z-1)*band
            plain=sq(delta[i]**2+extra)*a
            shift=sq(delta0[i]**2+extra)*a+t[i]*b
            static+=min(plain.b,shift.b)
    return band,paid,mart,static

def price(even,odd,base='.002493723',verbose=True):
    old=iv.dps
    iv.dps=42
    try:
        clip=R(4)**4/5**5*R('2.559')**5/8**4
        raw=rr(base)-clip*sq(R('.002307456')**2+R('.002315679')**2)-R('.000069701')
        rows=[]
        if verbose:print('D, transfer, same, band, projection, martingale, static, E_*Y lower',flush=True)
        for d in fees:
            transfer=R(transfers[d])/10**9
            same=charge(d,even,odd)
            band,paid,mart,static=price0(d,even,odd)
            stop=(raw-transfer-same-static-mart).a
            rows.append((stop,d))
            if verbose:print(d,*[float(x.b) for x in (transfer,same,band,paid.a,mart,static,stop)],flush=True)
        val,d=max(rows)
        if verbose:print('best D, stopped normalized lower',d,val,flush=True)
        return val
    finally:iv.dps=old

if __name__=='__main__':
    if len(sys.argv)==3:
        print('sensitivity only, T4 hypothetical even and odd RMS',*sys.argv[1:])
        price(*sys.argv[1:])
    else:
        assert len(sys.argv)==1
        sys.path.insert(0,str(here.parent))
        import certificate
        o,e=certificate.joint()
        price(e,o)
