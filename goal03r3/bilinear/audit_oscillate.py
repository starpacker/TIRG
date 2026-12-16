"""Independent checks of oscillate, without importing its code."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from mpmath import iv
iv.dps=35
R=iv.mpf
def rectangles():
    def P(x):return min(410*max(x-119,0)**3,F(999,24000)*x**4)
    def test(a,b,c,d):
        L=(P(d)-P(a)-500)*F(10000,9999)
        if L<=0:return 1
        A=max(0,F('.000165')*a**3-F('1.1')*a-d)
        if 250*A*A>=L:return 1
        B=max(0,c**3/6000-F('.999')*c-b)
        T=250*B*B+(c**4-b**4)/24-41*b*b
        f=F('.0908')**2*b**4
        if T>=L+f and (T-L-f)**2>=4*L*f:return 1
        assert max(b-a,d-c)>F(1,10**8)
        if b-a>F(7,5)*(d-c):
            u=(b-a)/3
            return sum(test(a+i*u,a+i*u+u,c,d) for i in range(3))
        u=(d-c)/3
        return sum(test(a,b,c+i*u,c+i*u+u) for i in range(3))
    print('ternary rectangles',test(*map(F,[0,240,119,240])))
    assert F('.01')*F('98.415')/6==F('.81')**2/4
    assert F('5.74')**2/4000<F('.0908')**2
    assert 250*(F(240,6000)-F('1.999')/240)**2-F(41,240**2)>(F('.0908')+F('.21'))**2
    assert F('.9999')*F('.21')**2>F(1,24)
def shape(t,lim=133):
    y=z=R(0)
    for b,n in ((110,18200000),(124,68000000),(133,57000000)):
        if b>lim:continue
        s=iv.sqrt((t-b)*(t+b))
        y+=n*(iv.log(t+s)-iv.log(R(b)))
        z+=n/s
    return y,z
def planes():
    rows=(Path(__file__).resolve().parents[1]/'oscillate'/'planes.txt').read_text().splitlines()
    cuts=[[] for _ in range(3)]
    mins=[R('1.e12')]*3
    for row in rows:
        a,b,i,t,u,V,p=row.split()
        a,b,i=int(a),int(b),int(i)
        t,u,V,p=map(R,[t,u,V,p])
        cuts[i].append((a,b))
        V*=10**6
        assert a<=t<=b and 0<u<=240 and 0<=p<1 and i in [0,1,2]
        assert all(not(a<j<b) for j in (110,124,133))
        w=1/R(24000)-1/R(2*a*a)
        A=max(R(0),t**3/4000-R('.999')*t-u+w*V)
        B=max(R(0),t**3/4000-R('1.954')*t-R('.0000305')*V)
        H=t**4/16+23*t*t+a*V/24
        L=250*A*A+H-u**4/24-41*u*u-R('.0908')**2*u**4/(1-p)
        f,fp=shape(t,a)
        for x,y,z in product((a,b),(0,240**4),(0,20*150**3)):
            dt=x-t
            du=(y-u**4)/(4*u**3)
            dv=z-V
            dH=(t**3/4+46*t)*dt+a*dv/24
            dL=500*A*((3*t*t/4000-R('.999'))*dt-du+w*dv)+dH
            dL-=(u**3/6+82*u+4*R('.0908')**2*u**3/(1-p))*du
            dB=(3*t*t/4000-R('1.954'))*dt-R('.0000305')*dv
            if i==0:
                assert p==0
                J=H+dH
            elif i==1:
                v=max(R(0),u-119)
                J=410*v*v*(v+3*du)
            else:J=R('.999')*y/24
            val=J+R('.9999')*p*(L+dL)+250*B*(B+2*dB)-f-fp*dt
            assert val>(200000 if not i else 77000)
            if val.a<mins[i].a:mins[i]=val
    for c in cuts:
        assert c[0][0]==110 and c[-1][1]==150 and all(a<b for a,b in c)
        assert all(a[1]==b[0] for a,b in zip(c,c[1:]))
    print('support minima',*[q.a for q in mins])
def centers():
    s=R('137.5')
    x=(s/10,-s*R('.98575'))
    y=(R(0),s)
    def H(p):
        a,b=p
        return (a*a+46*b*b)/2+(a**4+6*a*a*b*b+3*b**4/2)/24
    def action(p,q,drive):
        a,b=p
        g=a+(a**3+3*a*b*b)/6
        l=46*b+(3*a*a*b+3*b**3/2)/6
        return 250*((q[0]-a+(g-R('.9')*drive*b*b)/1000)**2+(q[1]-b+l/1000)**2)
    h1=H(x)+action(x,y,1)
    h2=H(y)+action(y,x,0)+action(x,y,1)-action(x,y,0)
    gap=shape(s)[0]-max(h1,h2)
    print('true positive center margin',gap.a)
    assert gap>186239 and 140*iv.sqrt(123)<1600
    assert 140*(82+1600**2/R(6))<61000000 and 82+1600**2/2<1290000
    assert 140**2*R('5.74')<113000 and 280*R('5.74')<1700
    assert 3*500*62000*1300+2*61000000<10**12
    assert 135<abs(x[1]) and 250*(R('.0002475')*135**3-R('2.66')*135)**2>100000
    assert (246*14+12)*iv.log(10)+62*iv.log(2*iv.pi)+500<10000
def global_checks():
    r=R('.0305')
    gap=6*r+R('.5')-R('1.17')*iv.sqrt(2)/110-(4*r+1/R(6))**2/(4*r*(1+1/R(44)))
    assert gap>0
    print('departure minimum',gap.a)
    t=R(110)
    a,b=R('.0002475'),R('2.66')
    assert (a*t*t-b)*(3*a*t*t-b)>t*t/4000-R('1.954') and 6*a*a*t*t-4*a*b>1/R(4000)
    assert 3+64*(501+R('61.5')*iv.log(10000))<70000
    d,m=R('.999')/24,R('.0000305')
    A=d*(R('1.5')+1/(4000*m))
    B=d*R('1.954')/m+d*d/(1000*m*m)
    t=R(150)
    f,s=shape(t)
    assert A*t**4-B*t*t-f>15000000 and 4*A*t**3-2*B*t-s>2/t
    assert 6*A*t*t>B
    assert R('1.5')*145**4>160**4 and R('1.5')*135**4>149**4
    assert min(410*30**3,R('.999')*149**4/24)>11000000
    for i,x in enumerate(map(R,['196.5','196.5','225.84'])):
        f,df=shape(x)
        l=2*df+4
        G=4*R('.999')/R('.000224')
        y=l/(2*G)
        price=2*f-2*df*x+l*y-G*y*y
        if i==0:price+=135*l
        elif i==1:price+=145*l+70000+iv.log(5)-11000000
        else:
            U=(4*l/R('.999'))**(1/R(3))
            price+=l*U-R('.999')*U**4/16+70000+iv.log(5)
        print('second moment',i,price.b)
        assert price<238380640
    assert iv.log(12*10**12)<40 and 2*169999-238380640-40>-239000000
if __name__=='__main__':
    rectangles()
    planes()
    centers()
    global_checks()
