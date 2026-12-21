"""Same angular moments as score_apply/static, split by zero-mode degree."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'score_apply'))
import static as old
from static import F,cache,comb,delta,mm,load,out
@cache
def budget(k,i,l):
    if not k:return old.absolute(2*i,2*l)*delta**l
    slot=mm.K.index(k)
    ans=F()
    for a in range(2*i+1):
        for b in range(2*l+1):
            for m in range(3):
                u=tuple(m*int(j==slot) for j in range(3))
                ans+=comb(2*i,a)*comb(2*l,b)*mm.item(slot,2,a,b,2*i-a,2*l-b,u)
    return ans*delta**l
