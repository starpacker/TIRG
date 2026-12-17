"""Independent sign audit, no new rows. Rebuild both backward levels and both names of each rank.
T4 inputs are in even,odd order before the cap. Check external cap/TV prices separately.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here/'pupil'/'audit'))
import backward as B, symmetric as S
from heat_profile import certify
import numpy as np
def audit(even,odd):
    certify()
    B.archived()
    main=B.central(False)
    values=[]
    bills=[]
    for n in (256,512):
        with np.load(B.here/f'tails_{n}.npz') as z:
            top=z['top']
            labels=z['idx']
            t,s=z['t'],z['scale']
            assert len(set(z['sha']))==n
            assert np.array_equal(z['ranks'],B.ranks)
            assert top.shape==labels.shape==(128,3,272)
            assert top.min()>0 and np.min(np.diff(top,axis=0))>=0
            assert 0<=labels.min() and labels.max()<n*16384
            assert np.min(np.diff(np.sort(labels,axis=0),axis=0))>0
            if n==256:
                sha=z['sha']
                t0,s0=t,s
            else:
                assert np.array_equal(sha,z['sha'][:256])
                assert np.array_equal(t,t0) and np.array_equal(s,s0)
                assert (top>=values[0]).all()
        with np.load(B.here/f'extra_{n}.npz') as z:
            rows,upper=z['rows'],z['maxima']
            assert len(set(rows))==len(rows)==(60 if n==256 else 160)
            assert upper.min()>0
        # Work from the complete first-stage label array. Replace each retained
        # label by its capped 64-direction ceiling. A bank of 128 new copies
        # of the original 128th value dominates every missing rank.
        changed=top.copy()
        for row,u in zip(rows,upper):
            i,j,k=np.nonzero(labels==row)
            changed[i,j,k]=np.minimum(changed[i,j,k],u[j,k])
        censored=np.maximum(changed,top[:1])
        censored.sort(axis=0)
        assert (censored<=top).all()
        values.extend([top,censored])
        bills.extend(S.probs(n,t,s,b) for b in (False,True))
        print('level, changed entries',n,np.count_nonzero(censored!=top),flush=True)
    ans=[]
    for j in range(3):
        charged=[]
        for k in (2*j,2*j+1):
            tail=B.layer(values,bills,j,B.caps[k])
            charged.append(main[k]+tail)
            print('column, cap, signed upper after cap, positive tail, total',j,B.caps[k],
                  *map(float,(main[k],tail,charged[-1])),flush=True)
        ans.append(min(charged))
    e,o,u=ans
    assert e>0 and o>0 and u<0
    g,h=F(even)+F('5.126e-6'),F(odd)+F('6.847e-6')
    value=64*(F('.812')*g*g+F('.569')*h*h)*(319000*e+709000*o)
    k=isqrt(value.numerator*10**24//value.denominator)
    cross=F(k+1,10**12)
    assert (cross-F('1e-12'))**2<=value and cross**2>value
    bound=u+cross+F('.106401')
    print('T4 before cap, micro-unit backward upper, cross bound, final upper',even,odd,
          *map(float,(u,cross,bound)))
    print('oriented mean lower',-bound/10**6)
    assert bound<0 and not set(sys.modules).intersection({'law','project','replay'})
    return -bound/10**6
if __name__=='__main__':
    assert len(sys.argv)==3
    audit(*sys.argv[1:])
