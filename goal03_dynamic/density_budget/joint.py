"""Sharper version of the complete same-time ledger with probability normalization."""
import importlib.util as u
from pathlib import Path
hereB=Path(__file__).resolve().parent
s=u.spec_from_file_location('static_octet_ledger',hereB/'account.py')
b=u.module_from_spec(s)
s.loader.exec_module(b)
F,read,lo,hi,sqrt=b.F,b.read,b.lo,b.hi,b.sqrt
def ledger(rep,replace=None):
    baseline=read('density_current_delta/account2')['partial']['old']
    v=read('density_reprice/checked')
    E=F(read('density_outer/combined')['normalization']['energy'])
    high=F(read('density_outer/tail')['by_zero']['9,10 together']['all'][0])
    x=read('density_budget/checked')[rep]
    low=read('density_cycle/lower' if rep=='after_returns'else 'density_budget/low')
    a,g,r,t,n,m=map(F,x['negative'])
    if replace is not None:n,m=replace
    p=a*a+g*g+r*r+t*t
    q=n*n+m*m
    # The two groups share E. The unconstrained allocation has high share E*q/(p+q).
    e=min(high,E*q/(p+q))
    small=sqrt(E*p)
    charge=sqrt((E-e)*p)+sqrt(e*q)
    offset=F(v['r6'])+F(low['increment_center'][0])
    def subtract(fee):return {k:lo(F(y)+offset-fee) for k,y in baseline.items()}
    return dict(total_energy=hi(E),high_energy=hi(high),lower_charge=hi(small),joint_charge=hi(charge),
        without_9_10=subtract(small),with_all_orders=subtract(charge),full_sign=None,reopen=False,gate_D=False)
if __name__=='__main__':print(b.json.dumps({k:ledger(k)for k in ['after_octet','after_returns']},indent=1))
