"""Upper price for the original weighted reverse current, with affine correction."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_adjoint4'))
from bound import root,up,s
X=10**18
def solution(m,space,solve,name):
    rhs=m['rhs']
    widths=m['radii']
    assert len(rhs)==len(widths)==7959 and min(widths)>=0
    y=s.propose(space,[[q*10**10 for q in rhs]])[0] if solve else s.read('density_mark_center/'+name)
    assert len(y)==7959 and max(map(abs,y))<9*X and all(type(v)==int for v in y)
    z=s.exact_mv(space,[y])[0]
    beta=1<<40
    quad=F(sum(v*t for v,t in zip(y,z)),X*X*beta)
    er=F(sum((abs(a*10**6-c)+e*10**6)**2 for a,c,e in zip(rhs,z,widths)),(beta*X)**2)
    error=root(er)
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    correction=(root(quad)+error*root(1/floor))**2
    total=correction+F(m['direct'])
    return quad,error,correction,total,y
def check(space,solve):
    m=s.read('density_mark_center/fixed')
    k=F(m['k']);w=F(m['weight'])
    assert k==F(s.read('density_current_delta/form2')['B_upper'])/288
    assert w==F('1.35') and F(m['alpha'])==(1-F('.6075'))/k-1
    quad,error,correction,total,y=solution(m,space,solve,'answer')
    N=F(m['N_g'])+total/(2*k*w)
    A=list(map(F,s.read('density_multiplier_t/checked')['units'][0]))
    dual=sum(a*a*(K+F('2.974'))**2/(4*n*K)for a,n,K in zip(A,[6,24,12],[9,45,18]))
    fee=root(dual*N)
    old=s.read('density_current_delta/account2')
    assert fee>0 and root(dual*F(old['N']))>=F(old['joint_current'])-F(1,10**17)
    return dict(direct=m['direct'],quadratic=up(quad),linear_residual=up(error),inverse=up(correction),
        total=up(total),N_g=m['N_g'],N=up(N),solution_scale=X,dual=up(dual),joint_current=up(fee),
        T_ball=old['T_ball'],T_center=old['T_center'],history=up(fee+F(old['T_ball'])+F(old['T_center']))),y
if __name__=='__main__':
    result,y=check(Path(sys.argv[1]),'--solve'in sys.argv)
    print(json.dumps(result,indent=1))
    if '--store'in sys.argv:
        for name,data in [('checked',result),('answer',y)]:
            with (here/(name+'.json')).open('x',encoding='ascii')as f:json.dump(data,f,indent=1 if name=='checked'else None);f.write('\n')
    else:assert result==s.read('density_mark_center/checked')
