"""Control B's unchanged martingale witness with all-field v dissipation."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'b_floor'))
import bound as b
assert __debug__ and b.here==here.parent/'b_floor'
read=b.read
alpha=F('.66871')
def update():
    for k,row in {**read('free_mean/mixed'),**read('transverse_tilt/extended')}.items():
        p=int(k)
        if p>24:continue
        v=row['steps'].get(str(p//2))
        if v:
            b.B[p]=min(b.B[p],F(v['gradient']))
            b.W[p]=min(b.W[p],F(v['moment']),b.B[p]/9)
    assert not any(f.cache_info().currsize for f in (b.mode,b.single,b.disp,b.raw,b.component))
    old=read('force_review/high2')
    force=read('free_mean/single')
    for l,d in read('paired_caps/moments').items():
        k=str(b.K['adc'.index(l[1])])
        u=F(d['upper'])
        old[k]['4'][0]=str(min(u,F(old[k]['4'][0])))
        old[k]['3'][0]=str(min(F(force[k][0])*b.rt(u),F(old[k]['3'][0])))
    b.read=lambda tag:old if tag=='force_review/high2' else read(tag)
    b.e.mode=b.mode
    b.e.H[2]=F('1.171432')
    b.e.cn[2]=F()
    for p in (4,6):
        b.e.H[p]=improve(p)
        b.e.cn[p]=alpha
    b.e.c.cache_clear()
@cache
def improve(p):
    assert p in (4,6)
    prior=read('b_floor/checked')['flow'][str(p)]
    H=F('1.171432') if p==4 else improve(4)
    L=F(prior['H'])
    for _ in range(12):
        v=b.priced(p,H,L)
        assert v<=L
        L=v
    return L
def run():
    b.quartic()
    b.orbit_check()
    b.e.check_noise()
    b.old.algebra()
    update()
    L,D,U,choices=b.ou()
    angular,mixed,C,U0=b.angular()
    R=min(*mixed,min(angular)+C)
    noise=b.e.sensor([b.pair(i,4) for i in b.I])
    M=(L+D+U+R)**2+sum(noise)
    assert M<F(read('b_floor/checked')['M2'])
    out=b.out
    result=dict(modes={p:[out(b.mode(i,p)) for i in b.I] for p in (2,3,4)},
       flow={p:out(improve(p)) for p in (4,6)},cn=str(alpha),
       drift=choices,ou_clean=list(map(out,[L,D,U,R])),angular=list(map(out,angular)),
       mixed=list(map(out,mixed)),increment=out(C),sensor=list(map(out,noise)),
       M2=out(M),mean_lower=str(b.old.mean),KL_lower=out(2*b.old.mean**2/M,True))
    return result
if __name__=='__main__':print(json.dumps(run(),indent=1))
