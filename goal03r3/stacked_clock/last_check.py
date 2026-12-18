"""Cross-check the continuation using the angular law and stable local gate evaluation."""
from intervals import R,iv,grid,levels,F
from math import factorial
def split(action,score,accept,one_sided=False):
    # Rational polynomial stage. Returns the common damping separately.
    n=35 if one_sided else 210
    assert all(isinstance(z,F) for z in (action,score,accept))
    assert 0<=accept<=1 and action>=0
    a=F('.25' if one_sided else '7.5')
    t=F(1)
    for j in range(n,0,-1):t=1+t*score/j
    if not one_sided:assert t>0
    t=max(0,t) if action<=a else F(0)
    return (t*accept,t*(1-accept)),action
def check():
    iv.dps=65
    assert grid[levels.index(2257)]==36
    cost=(iv.sqrt(R('225.7')-iv.log(113))-iv.sqrt(R('38.4')))**2
    assert cost>75 and 128*300*iv.exp(-60)*R('1.079')**64<R('1e-18')
    print('angular-only first exit cost',cost.a)
    cases=0
    for a in map(F,('0','.01','.25','.6','7.5','8')):
        for s in map(F,('-98','-7','-1','0','2','52')):
            for n in (35,210):
                (u,v),h=split(a,s,F(3,7),n==35)
                t=sum(s**j/factorial(j) for j in range(n+1))
                assert u>=0 and 4*u==3*v and h==a
                assert u+v==(max(t,0) if a<=F('.25' if n==35 else '7.5') else 0)
                cases+=1
    print('deterministic polynomial and gate tests',cases)
if __name__=='__main__':
    assert __debug__
    check()
