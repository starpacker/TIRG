"""Pay U^4 with the cubic Bochner weights and a quartic target."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'weighted_cv'))
from check import *
offers={9:(11500,1800,'.13','1.44','.135','2.13'),
       18:(9600,100,'.14','1.33','.15','1.27'),
       45:(9100,80,'.15','2.34','.15',0)}
def solve(K):
    A,B,r,a,s,b=map(F,offers[K])
    assert min(A,B,a,b)>=0
    c=F('.188')
    assert 1-F('.03058')*rt(435)-F('.0004')*435>c and F('.008')/(1-c)<F('.01')
    rows=[(a,r),(b,s)]
    stats={}
    for t in (0,1):
        for k in (9,81):
            G=A+t*(B-U**4)+sum(x*((t*(1+c*K)-1)*(y*y+d*v)**3-upper(3,d,0,k,False)/2) for x,d in rows)
            stats[str((t,k))]=[certify(convert(G,sgn,ax)) for sgn in (-1,1) for ax in (0,1)]
    base=read('six_defect/weighted.json')
    v0=F(base['mode'][str(K)][0]['upper'])
    p=(A*F(base['W'][0])+sum(x*fee(d,F(1)) for x,d in rows))/sized[K]+B*v0
    return dict(upper=out(p),cover=stats)
if __name__=='__main__':
    print(json.dumps({K:solve(K) for K in offers},indent=2))
