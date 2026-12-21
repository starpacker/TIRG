"""Lower-vertex and global A1 remainder checks on the saved signed Bernstein branch."""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import os,sys
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
hereg=Path(__file__).resolve().parent
sys.path.insert(0,str(hereg.parent/'density_lag_onebern'))
from finish import *
def loadop(kind):
    v=json.loads((hereg.parent/('density_time_guard/'+kind+'.json')).read_bytes())
    return np.asarray(v['matrix'])/v['scale']
AB=loadop('absolute')[:12,:10]
ORD=loadop('vertex')[:12,:10]
sizeG=json.loads((hereg/'size.json').read_bytes())
colsG=json.loads((hereg/'columns.json').read_bytes())
countG=json.loads((hereg/'counts.json').read_bytes())
B=controls(16)
assert max(abs(B).sum(axis=1))<10.
def linear(X,P):
    sh=X.shape[:-1]
    return (X.reshape(*sh,3,10)@P.T).reshape(*sh,3*len(P))
def upper_time(x):return linear(x,abs(B)+1.e-10)
def volume(s):
    F=sum(np.asarray(colsG[k]['cost'])for k in lag.parts(s))*(1+2e-6)
    coarse=sum(np.asarray(sizeG[k]['coarse'])for k in lag.parts(s))[:,None]*(1+2e-6)
    U,R,absLD=F
    # Gaussian quadrature/analytic kernel and T0 regrouping, then a-posteriori reconstruction.
    moment=coarse*5.e-11
    solve=R+5.e-12*(U+absLD)
    rel=np.ones((10,1))*2.e-7
    rel[5:7]=3.e-8
    rel[7:]=2.e-10
    arithmetic=rel*absLD
    return moment+solve+arithmetic,dict(moment=moment,compression=solve,linear=arithmetic)
def lower_guard(s,gram):
    assert max(countG[s].values())<1.3e9 and Fraction(countG['hs'])<12
    lengths=abs(B)+1.e-10
    Y=np.asarray(sizeG[s]['pre'])*(1+2.e-6)
    source=AB[:9,:7].copy()
    source[7,6]=sqrt(12*6*6*7)
    angle=source@Y
    # 1..6: actual signed outputs, then the absolute Gram sum; 7..8: full overlap.
    diag=np.sqrt(np.maximum(0,gram.diagonal(axis1=-1,axis2=-2).reshape(9,-1)))
    charge=(upper_time(diag)*1.00001)**2*1.e-9
    charge[7:]=5.e-7*upper_time(angle[7:])**2
    # Bernstein perturbation. Recomputed values are for the given rounded B.
    val=np.sqrt(np.maximum(0,linearGram(gram)+charge))
    val+=linear(angle,np.ones_like(lengths)*1.e-10)
    # D4 output additions, linear and exchange errors on n<=6
    val[1:7]+=1.e-7*upper_time(angle[1:7])
    return np.pad(val,((0,3),(0,0)))
def linearGram(gram):
    return np.einsum('tj,akjl,tl->akt',B,gram,B,optimize=True).reshape(9,-1)
def handoff(X):
    P={s:np.maximum(0,x)*(1+1.e-7)for s,x in X.items()}
    return price_axis(P,16)
def run_guards(high):
    low={};all0={};fix={};raw={};costs=defaultdict(dict)
    for s in 'ad':
        gram=np.load(hereb/'mixed_gram.npz')[s]
        plain=np.pad(np.sqrt(np.maximum(0,linearGram(gram))),((0,3),(0,0)))
        low[s]=lower_guard(s,gram)
        raw[s]=plain+high[s].reshape(12,-1)
        all0[s]=low[s]+high[s].reshape(12,-1)
        w,labels=volume(s)
        for name,x in labels.items():costs[name][s]=AB@upper_time(np.broadcast_to(x,(10,30)))
        fix[s]=all0[s]+AB@upper_time(w)
        print('m<=6',s, np.max(low[s]-plain,axis=1),'D3', np.max(AB@upper_time(w),axis=1))
    budgets={k:handoff(z)for k,z in dict(plain=raw,low=low,pre=all0,full=fix,**costs).items()}
    print({k:z['total']for k,z in budgets.items()},flush=True)
    print(budgets['full'],flush=True)
    return budgets
if __name__=='__main__':
    p=hereg/'guarded.npz'
    if '--baseline'in sys.argv:p=hereb/'angles16.npz'
    q=run_guards(dict(np.load(p)))
    if '--store'in sys.argv:
        assert '--baseline'not in sys.argv
        with (hereg/'budget.json').open('x')as h:json.dump(q,h,indent=1);h.write('\n')
