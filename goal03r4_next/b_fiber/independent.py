"""Second B verification in probability units with no fixed-point arithmetic."""
import sys
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from itertools import product
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'joint_review'))
import cube
from cube import E, R, v, sqrt, max2, min2, atanh, phi, log, lam, A, tau
cube.d=R('3.01')
cube.b=R('4.59')
cube.W=R('1.22')
@lru_cache(None)
def direct(r0,t0,leg):
    r=v(r0)
    p=1+r
    q=1-r
    qeff=min2((1+leg*r)*sqrt(1-v(t0)**2),q)
    w=min2(E(tau)*qeff,sqrt(p*q))
    x=max2(R(0),A*w/p-lam)
    y=max2(R(0),A*w/q-lam)
    attenuation=log(A*A/((lam+x)*(lam+y)))
    return 1-x,1-y,A*E(tau)*attenuation
cube.direction=direct
def main():
    u=R('.125')
    r=R('.05')
    k=2*u*atanh(u)/phi(u)
    assert 2*r/(1-r)<u and k<cube.b and k*phi(r)<cube.d*r*r*A/2
    todo=[(((Q(0),Q(1)),)*3,0)]
    count=Counter()
    while todo:
        box,j=todo.pop()
        if max(hi for lo,hi in box)<=Q(1,20) or (max(hi for lo,hi in box)>Q(1,10) and cube.verify_box(box)):
            count[j]+=1
            continue
        # Also check the first-generation children of a small box.
        # To avoid importing the old .1 core through verify_box, resolve
        # the shell (.05,.1] using the full fixed-support test as well.
        if max(hi for lo,hi in box)<=Q(1,10) and shell(box):
            count[j]+=1
            continue
        assert j<15
        todo.extend((B,j+1) for B in product(*[[(l,(l+h)/2),((l+h)/2,h)] for l,h in box]))
    assert sum(Q(x,8**j) for j,x in count.items())==1
    print('independent probability units',sorted(count.items()),'leaves',sum(count.values()))
def shell(box):
    r,y,z=[(lo+hi)/2 for lo,hi in box]
    valid=[set(product(range(3),repeat=2)) for _ in range(2)]
    for i,j,k in product(*box):
        x=v(i)
        c=(1+x)*cube.half(j,y)[0]+(1-x)*cube.half(k,z)[0]
        a=cube.affine(i,r,j,y,1)
        b=cube.affine(i,r,k,z,-1)
        for sign,s in zip((1,-1),valid):
            lhs=cube.price(i,j,k*sign)
            s.intersection_update((l,m) for l,d in enumerate((a,b,(a+b)/2)) for m,t in enumerate(cube.chord(i,r)) if lhs<=c+d+t)
            if not s:return False
    return True
if __name__=='__main__':
    assert __debug__
    main()
