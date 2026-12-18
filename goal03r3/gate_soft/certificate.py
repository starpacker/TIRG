"""Simultaneous risk and weighted real-gate prices."""
from factors import scales,here,sys,price,np
from scan import check_freeze,radii,units
from weight import conversion,correction,iv,R
from functools import lru_cache
import normal,csv,hashlib
iv.dps=48
N=393216
levels=(23760,29700,35640,40000,45000,50000,60000,70000,80000,100000,120000,150000,210000,300000,550000,1000000)
def constants():
    assert len(scales)==3 and tuple(990*c for c in scales)==levels[:3]
    assert len(levels)==16 and N==96*4096
    risk=48*(3*iv.exp(-R('12.5'))+len(levels)*iv.exp(-N*normal.cdf(39300000)))
    assert risk<R('.000580')
    assert iv.log(2)*10**22>6931471805599453094172
    assert iv.log(2)*10**22<6931471805599453094173
    print('additional risk, combined with gate_lift',risk.b,(risk+R('.00324')).b)
    from itertools import product
    modes=[1+9*sum(a*a for a in v) for v in product(range(-3,4),repeat=3) if sum(a*a for a in v)<=9]
    assert len(modes)==123 and sum(modes)==6495 and sum(g*g for g in modes)==408471
    assert sum(1/R(a) for a in modes)<R('2.05')**2
    for a,b,d,e in [('2.05','1.44','1.62','1.72'),('11.1','3.34','5','6.1')]:
        assert R(a)<R(b)**2 and R(a)**2<R(d)**3 and R(a)**3<R(e)**4
    assert R('4.79')**4>525 and R('9.06')**2>82 and R('11.1')**2>123
    assert R('13.2')**2>R('.02')**2*650**2+R('2.28')**2
    assert R('2.28')/R('2.68')*(1-R('.99732')**63)<R('.146')
    print('deterministic constants checked')
    return risk.b
@lru_cache(None)
def pi_tail(h):
    p=normal.cdf((393+h)*100000)
    return min((w*p+t).b for j in range(44,97) for w,t in [conversion(R(j)/4)])
def layers():
    with (here/'spheres.csv').open() as fp:
        data=csv.reader(fp)
        assert next(data)==['block','signed_sha','center_error','DFT_error']+['r'+str(r) for r in radii]
        rows=list(data)
    assert [int(r[0]) for r in rows]==list(range(96))
    assert len(set(r[1] for r in rows))==96 and all(len(r[1])==64 for r in rows)
    assert all(max(float(r[2]),float(r[3]))<1e-8 for r in rows)
    with np.load(here/'triggers.npz') as data:T=data['trigger']
    assert T.shape==(96,4096) and T.min()>0
    print('trigger matrix SHA',hashlib.sha256(T.astype('<i4').tobytes()).hexdigest())
    table=np.array([list(map(int,r[4:])) for r in rows])
    assert table.shape==(96,len(radii)) and table.min()>0
    assert np.array_equal(table[:,0],T.max(1))
    mx=table.max(0)
    charges={}
    for l,v in zip(levels,levels[1:]+(2740000,)):
        h=max((r for r,m in zip(radii,mx) if m<l),default=-1)
        if h<0:
            print('no radius',l)
            continue
        fee=R(v-l)/units*pi_tail(h)
        print('trigger, radius, price',l,h,fee.b)
        charges[l]=fee.b
    return charges
def dynamic():
    # Subtract exactly the old static trigger addend, keeping all other analytic fees.
    src=here.parent/'gate_lift/martingale/flow.py'
    script=src.read_text('utf-8-sig')
    assert script.count('    costs()')==1
    mark="trigger=16*(g*R('.000033777455')+R('.000001276973'))"
    assert script.count(mark)==1
    context={'__file__':str(src),'__name__':'static_free'}
    exec(script.replace(mark,'trigger=R(0)').replace('    costs()','    # only deterministic inputs'),context)
    v=context['flow']()
    assert v<R('.000185142565')
    return v
def evaluate():
    check_freeze()
    constants()
    charges=layers()
    fixed=dynamic()
    with (here/'products.csv').open() as fp:
        rows=[tuple(map(int,row)) for row in csv.reader(fp)]
    assert [r[0] for r in rows]==list(range(96))
    assert all(len(r)==15 for r in rows)
    assert sum(r[1] for r in rows)==83397 and sum(r[2] for r in rows)==10420
    w,t=correction()
    best=None
    for i,c in enumerate(scales):
        hits,total,v,z=(sum(row[j] for row in rows) for j in range(3+4*i,7+4*i))
        prod=(iv.exp(R(v)/10**13)+iv.exp(R(z)/10**13))/2
        m=1-iv.exp((iv.log(prod)-R('12.5'))/N)
        unit=R(c)/1000
        product=(w*m+R('.99')*t)*unit
        print('scale, top-ups, units, logs, product price',c,hits,total,v,z,product.b)
        if not all(a in charges for a in levels[i:]):continue
        tail=sum(charges[a] for a in levels[i:])+R('2.74')*R('4e-9')
        trigger=16*(product+tail)
        T=fixed+trigger
        print('scale, tail with bad, static gate, dynamic',c,tail.b,trigger.b,T.b)
        if best is None or T.b<best:best=T.b
    assert best is not None
    print('smallest dynamic price',best)
    return best
if __name__=='__main__':evaluate()
