"""Late adjoint derivative. Real stationary displacement bounds only."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/k) for k in ('decay_lag','collapse')]
from price import Q
from estimate import load,out,rt
series=lambda x:list(map(F,x))
def run():
    data=load('late/pairs')
    f=load('late_fields/checked')
    more=load('joint_modes/checked')
    for idx,(i,k) in enumerate(zip('adc',('9','18','45'))):
        rev=series(data['Dminus2'][i])
        force=[F(x)**2 for x in load('strong_angular/force')[k]['rms']]
        field=series(data['moments'][k]['2'])
        J=series(f['triple'][i])
        for u in [3,4]:
            J[u]=min(J[u],F(more[str(idx)+str(2*u)]['upper']),F(load('orbit_new/prices')[i+str(2*u)]['upper']))
        col=series(load('jac_cost/checked')['upper'][k])
        for p in range(4):
            r=data['labels'][i+str(p)]
            def bound(x):
                return min(rt(Q(j,x,p+1,p)*J[6-j]) for j in (2,3,4))
            C=bound(rev)
            r['late']=out(min(F(r['late']),C))
            r['late_M']=out(bound(field))
            D=bound(force)
            # Off-diagonal Jacobian entries share a column. Use one Cauchy for its terminal contraction.
            terms=[]
            q=F(k)+F('2.974')
            t=F(p+1,250)
            integral=t*(1-q*t/2+(q*t)**2/6)
            for j in (2,3,4):
                cost=36*J[5-j]
                for b in 'acd':
                    count='acdd'.count(b)-(b==i)
                    if not count:continue
                    distinct={'a':4,'d':1 if b=='d' else 2,'c':1}[i]
                    cost+=count**2*F(f['pair'][i+b][6-j])/distinct
                v=Q(j,col,p+1)
                terms.append(2*integral*rt(v*cost))
            r['late_R']=out(D+min(terms))
            r['components']=[out(D),*map(out,terms)]
    return data
if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
