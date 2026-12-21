"""Optional proposals for the simultaneous current and compensated active field."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_current'))
from propose import problem,setup
import targets,numpy as np
from fractions import Fraction as F
def solve(w='0.9',it=1800,lam='1.26462075',L='2.45317296',C='35'):
    T=30
    targets.lam=F(lam)
    raw=targets.terms(F(w),F(L),F(1),F(C),T)
    target=[v-F(4,T)*row[6]for v,row in zip(raw,setup()[2])]
    solver,mats=problem(target,int(C),T)
    matrix=mats(solver(it))
    margin=min(np.linalg.eigvalsh(u)[0]for u in matrix)
    print('margin',w,margin,flush=True)
    assert margin>1.e-8
    _,_,slots,_=setup()
    diff={};last={};vals=[]
    scale=10**12
    for j,(i,a,r,z,b,V,h,v) in enumerate(slots):
        cur=F(round(matrix[i][a,r]*scale),scale)
        vals.append(cur)
        diff[z]=diff.get(z,F())+b*(target[j]-cur)
        last[z]=j,b
    for z,(j,b)in last.items():vals[j]+=diff[z]/b
    return dict(C=C,w=w,lam=lam,charge=4,L=L,T=T,entries=list(map(str,vals)))
if __name__=='__main__':
    case='2' if '--new'in sys.argv else ''
    d=solve('1.35',1500,'1.215','2.45331337') if case else solve('0.9',2200)
    if '--store'in sys.argv:
        with (here/('gram'+case+'.json')).open('x',encoding='ascii')as f:json.dump(d,f,separators=(',',':'));f.write('\n')
