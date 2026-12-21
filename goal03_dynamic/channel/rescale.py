"""Reprice all common fourth-moment terms in the two stationary current inequalities."""
from fractions import Fraction as F
from orbit import load,frac,s,up
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'current_cv'))
from shift import joint
old=load('weighted/moments.json')['costs']
def ratio(e):
    p=F(old['field']['4'])
    return min(1,(frac[4]+max(0,e-F('.1'))*p)/(F(old['gradient']['4'])+e*p))
def adjust(data,oriented):
    d={}
    for key,(z,e) in data.items():
        if key=='3' and oriented:
            z,e=oriented['upper'],oriented['eps']
        # exponent of R_4 in the previous symbolic estimate
        a={'-2':0,'-4':1,'2':F(1,4),'3':F(9,16) if oriented else F(3,4),
           'n3j2':F(1,4),'n3j3':F(1,2)}[key]
        d[key]=[s.out(F(z)*up(ratio(F(e)),a)),e]
    return d
def main():
    assert __debug__
    old_weight=load('current_cv/weighted.json')
    sensor=load('hodge/sensor.json')
    final={}
    for tag,row in load('current_cv/shift.json').items():
        p=load('current_cv/full.json') if tag=='full' else old_weight[tag]['trial']
        orig=joint(p,row['mixed'],row['oriented'],F(row['r']))
        assert orig==row['combined']
        p['higher']=adjust(p['higher'],row['oriented'])
        oriented=dict(zip(['upper','eps'],p['higher']['3']))
        d=joint(p,row['mixed'],oriented,F(row['r']))
        upper=F(d['upper'])+(F(sensor[tag]['independent']) if tag!='full' else 0)
        final[tag]=dict(higher=p['higher'],combined=d,upper=s.out(upper))
    v=load('hodge_flow/checked.json')
    pe=v['P_e']
    expense=adjust(pe['higher'],None)
    val=F(v['gamma_Pe_upper'])+F(pe['first'][1])+sum(F(u[0]) for u in expense.values())
    rw=F(v['w4'])*frac[4]/F(old['gradient']['4'])
    corr=s.rt((s.rt(F(v['g4']),4)+s.rt(rw,4))**4*F(v['sym_max']))
    r=F(v['c_minus_delta_lower'])-val-corr
    c=F(v['c_lower'])
    assert 0<r<c and F(final['full']['upper'])<F('1.188407')
    final['Bochner']=dict(higher=expense,Pe=s.out(val),corr=s.out(corr),lower=s.out(c*c/(2*c-r),True))
    assert F(final['Bochner']['lower'])>F(v['V_lower'])
    return final
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
