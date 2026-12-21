"""One common stationary norm for the four conditional tests. No numerical error enclosure."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_joint_current'))
from joint_price import price,F
getcontext().prec=56
def read(name):
    return json.loads((here.parent/(name+'.json')).read_bytes(),parse_float=D)
def parse(x):
    v=F(x)
    return D(v.numerator)/D(v.denominator)
def charge(components):
    k=[9,45,18]
    mult=[6,24,12]
    v=read('density_multiplier_t/inputs')
    sig=D(read('density_mark_center/camera_checked')['sigma'])
    tau=(D(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])+sig*D(v['variance']).sqrt()).sqrt()
    A=[];T=[];G=[];g=[]
    for j in range(3):
        for l,arr in enumerate([A,T,G]):
            arr.append(sum(D(M[j][l])for M in components))
        g.append(max(D(M[j][3])for M in components))
    q=sum(a*a*(s+D('2.974'))**2/(4*s*n) for s,n,a in zip(k,mult,A))
    second=tau/2*sum((a*a+sig*t*t)/n for a,t,n in zip(A,T,mult)).sqrt()
    third=(sum(x*y for x,y in zip(A,g))+sig*sum(G))/2
    joint,r=price(F(q))
    return dict(ATGg=[A,T,G,g],q=q,shared=parse(joint),velocity=second,explicit=third,tau=tau,sigma=sig,detail=r)
def run():
    ref=read('density_exact_end/bounded')
    a=read('density_mark_project/cost')['OU']
    one=read('density_lag_onepair/checked')['budgets']['all']
    two=read('density_lag_two_end/higher')['total']
    three=read('density_move_p/move')['all']
    matrices=[t['matrix'] for t in [a['terms'],one,two,three]]
    d=charge(matrices)
    low=D(ref['low_fee'])+D(a['low_residual'])
    total=d['shared']+d['velocity']+d['explicit']+low
    center=list(map(D,ref['center']))
    D0=center[0]+a['shift']-total
    D1=center[-1]+a['shift']+total
    return dict(status='INCONCLUSIVE',pilot=True,certified_signal=None,gate_D=False,reopen=False,
              unit='1e6 E O_Sigma / h^2',low_fee=low,center=center,shift=a['shift'],
              radius=total,diagnostic=[D0,D1],mean_scale=[x*D('1.6e-11') for x in (D0,D1)],
              standalone=[x['total']for x in (one,two,three)],**d)
if __name__=='__main__':
    r=json.dumps(run(),default=str,indent=1)
    if '--check'in sys.argv:assert json.loads(r)==json.loads((here/'pilot.json').read_bytes())
    print(r)
