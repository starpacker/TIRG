"""A disjoint scalar estimate. No current-center translation or shared squared radius."""
from pathlib import Path
import json,sys,os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'density_full_drift'))
from balance import evaluate
from fractions import Fraction as F
from math import isqrt,ceil
def rd(key):
    return json.loads((root.parent/(key+'.json')).read_bytes(),parse_float=F)
def rt(x):
    k=isqrt((x.numerator*10**48)//x.denominator)
    return F(k+int(k*k<x*10**48),10**24)
def up(x):
    y=str(ceil(10**12*x)).zfill(13)
    return y[:-12]+'.'+y[-12:]
def down(x):
    y=str((x*10**12)//1).zfill(13)
    return y[:-12]+'.'+y[-12:]
def run():
    p=rd('density_pair_guard/checked');assert not p['trial']
    fields=[rd('density_ou_guard/matrix')['circular']['matrix'],rd('density_lag_oneguard/cert')['matrix'],
            p['matrix'],rd('density_round_three/checked')['protected']['matrix']]
    v=rd('density_multiplier_t/inputs')
    sigma=F(rd('density_mark_center/mass_checked')['sigma'])
    tau2=F(rd('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])+sigma*rt(F(v['variance']))
    assert sigma<F('.425192')and tau2<F('.078723')**2
    A=T=G=F()
    for j,(K,m,key)in enumerate(((9,6,'(0, 0, 1)'),(45,24,'(0, 1, 2)'),(18,12,'(0, 1, 1)'))):
        a,t,g=[sum(F(z[j][k])for z in fields) for k in range(3)]
        assert min(a,t,g)>0
        A+=a*a*(K+F('2.974'))**2/(4*K*m)
        T+=(a*a+sigma*t*t)/m
        G+=F(v['moments'][key]['2'])*a+sigma*g
    assert A<245 and T*tau2<4*F('7.6')**2 and G<2*F('1.82')
    static=rd('density_exact_end/bounded')
    ou=rd('density_ou_static/checked')
    n=['.281','.635','.967','.204','.243']
    assert all(F(x)<F(y)for x,y in zip(ou['negative'],n))
    price=evaluate(n,[-6155729620,-562920336,-1333546894,1201710164])
    assert F(price['total'])<F('5.597')
    assert F(static['center'][0])-F(ou['center_loss'])>F('38.74')
    assert F(static['low_fee'])+F(ou['fee'])<F('.001')
    base=F('38.74')-F('.001')-F('5.597')-F('7.6')-F('1.82')
    err=sum(F(rd(k)[field])for k,field in [('density_time_guard/rational','bound'),('density_time_guard/inputs','total'),
                         ('density_pair_guard/direct','total'),('density_pair_guard/terminal','total')])
    results={}
    for label,file,key,value,adjust in [('all','checked','N','1.933','1.16'),('camera','camera_checked','N_camera','1.749','1.10')]:
        N,scale=map(F,(value,adjust))
        assert F(rd('density_mark_center/'+file)[key])<N
        assert scale**2*F('1.458')>=N
        current=rt(245*N)
        left=base-current-err*scale
        assert left>1
        results[label]=dict(N=value,scale=adjust,mark=up(current),external=up(err*scale),lower=down(left))
    return dict(static=price['total'],room=str(base),separate=results)
if __name__=='__main__':
    x=run()
    print(json.dumps(x,indent=1))
    path=root/'separate.json'
    if '--write'in sys.argv:
        with path.open('x')as f:json.dump(x,f,indent=1);f.write('\n')
    assert json.loads(path.read_bytes())==x
