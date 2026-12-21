"""Supplement: pay the velocity ball and center using the new density radius."""
from check import *
def price(sig):
    p=s.read('density_multiplier_t/inputs')
    G2=F(s.read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
    std=root(F(p['variance']))
    A,T,V,G=[list(map(F,v))for v in s.read('density_multiplier_t/checked')['units']]
    M=[F(p['moments'][str(k)]['2'])for k in [(0,0,1),(0,1,2),(0,1,1)]]
    tau=root(G2+sig*std)
    S=root(sum((a*a+sig*t*t)/d for a,t,d in zip(A,T,[6,24,12])))
    return tau*S/2,(sig*sum(G)+sum(a*b for a,b in zip(A,M)))/2
def run(space,solve):
    m=s.read('density_mark_center/mass')
    k=F(m['k']);d=F(m['d'])
    src=s.read('density_compensate/energy')
    assert d==144*k-F(src['b'])>0 and F(m['alpha'])==(1-F(src['eta']))/k-1>0
    quad,error,correction,total,y=solution(m,space,solve,'mass_answer')
    sig2=F(m['sigma_g2'])+total/(4*k*d)
    sig=F(up(root(sig2)))
    b,c=price(sig)
    return dict(direct=m['direct'],quadratic=up(quad),linear_residual=up(error),inverse=up(correction),
                total=up(total),sigma2=up(sig2),sigma=up(sig),T_ball=up(b),T_center=up(c),
                history=up(F(s.read('density_mark_center/checked')['joint_current'])+b+c)),y
if __name__=='__main__':
    result,y=run(Path(sys.argv[1]),'--solve'in sys.argv)
    print(json.dumps(result,indent=1))
    if '--store'in sys.argv:
        for name,data in [('mass_checked',result),('mass_answer',y)]:
            with (here/(name+'.json')).open('x',encoding='ascii')as f:json.dump(data,f,indent=1 if name=='mass_checked'else None);f.write('\n')
    else:assert result==s.read('density_mark_center/mass_checked')
