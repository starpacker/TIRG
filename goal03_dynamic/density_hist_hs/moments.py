from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_shift'))
from cheap import F,neg,defect,q,mass,fmt,load,directions,Counter,fac,json
from itertools import product
from math import comb
def Wick_product(A,B):
    a,b=Counter(A),Counter(B)
    L=sorted(i for i in a if b[neg(i)])
    for split in product(*(range(1+min(a[i],b[neg(i)]))for i in L)):
        c=a+b
        f=F(1)
        for i,j in zip(L,split):
            f*=comb(a[i],j)*comb(b[neg(i)],j)*fac(j)/q[i]**j
            c[i]-=j;c[neg(i)]-=j
        yield tuple(sorted(c.elements())),f
def compute(cam,s):
    obs=tuple(directions(cam))+tuple(neg(k)for k in directions(cam))
    row=load('density_history_schmidt/checked.json')[cam]['plus'if s==1 else 'minus']
    all={};second=F(0)
    for k in obs:
        D={():{(k,):F(17 if s==1 else 23,40)}}
        for word,v in defect(k,s).items():
            hidden=tuple(i for i in word if i not in obs)
            visible=tuple(i for i in word if i in obs)
            if hidden:D.setdefault(hidden,{})[visible]=v
        all[k]=D
        second+=sum(mass(tuple(sorted(A+B)),v)for A,V in D.items()for B,v in V.items())
    assert 0<=F(row['ranks']['0'])-(second/2)**2<F('1e-6')
    def block(k,l):
        R=Counter()
        for H,X in all[k].items():
            Y=all[l].get(tuple(sorted(neg(i) for i in H)))
            if not Y:continue
            hv=mass(H,F(1))
            for A,u in X.items():
                for B,v in Y.items():
                    for U,z in Wick_product(A,B):R[U]+=hv*u*v*z
        assert (not R[()]) or k==neg(l)
        return R
    hs=F();tr=Counter()
    for i,k in enumerate(obs):
        for l in obs[i:]:
            r=block(k,l)
            hs+=(2 if l!=k else 1)*sum(mass(H,v)for H,v in r.items())
            if k==neg(l):tr.update({H:2*v for H,v in r.items()})
    assert tr[()]==second
    trace=sum(mass(H,v)for H,v in tr.items())
    assert second**2<=trace and hs<=trace
    return dict(second_lower=fmt(second,False),second=fmt(second),matrix=fmt(hs),trace=fmt(trace),
        fourth_lower=fmt(4*F(row['half_squared_fourth_lower']),False),
        fourth=fmt(4*F(row['half_squared_fourth_upper'])),eighth=fmt(16*F(row['half_squared_eighth'])))
if __name__=='__main__':
    result={cam:{tag:compute(cam,s)for tag,s in [('plus',1),('minus',-1)]}for cam in 'AB'}
    file=here/'moments.json'
    if '--write'in sys.argv:
        with file.open('x',encoding='ascii')as f:json.dump(result,f,indent=2);f.write('\n')
    else:assert json.loads(file.read_bytes())==result
    print(json.dumps(result,indent=2))
