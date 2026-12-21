"""Project the modified active quadratic, then enforce the two equalities rationally."""
from propose import problem,setup
from targets import *
from math import lcm
def solve(C,w=F('.9'),arm=F(1),L=F('2.68793304'),it=1000):
    T=30
    target=terms(w,L,arm,C,T)
    solver,mats=problem(target,C,T)
    matrix=mats(solver(it))
    _,_,slots,_=setup()
    diff={};last={};vals=[]
    scale=10**12
    for j,(i,a,r,z,b,V,h,v) in enumerate(slots):
        cur=F(round(matrix[i][a,r]*scale),scale)
        vals.append(cur)
        diff[z]=diff.get(z,F())+b*(target[j]-cur)
        last[z]=j,b
    for z,(j,b)in last.items():vals[j]+=diff[z]/b
    return dict(C=str(C),w=str(w),arm=str(arm),L=str(L),T=T,entries=list(map(str,vals)))
if __name__=='__main__':
    import sys
    print(json.dumps(solve(*map(F,sys.argv[1:])),separators=(',',':')))
