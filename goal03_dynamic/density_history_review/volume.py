"""Independent volume check of the two possible earliest-read sectors."""
from pathlib import Path
from collections import Counter
import sys
rootp=Path(__file__).resolve().parent
sys.path.insert(0,str(rootp.parent/'density_time_guard'))
from window import itineraries,code
from fractions import Fraction

def volume():
    """Separate audit of d(t,y) occupied volume, without exposure signs or quadrature."""
    sys.path.insert(0,str(rootp.parent/'density_time_guard'))
    from window import schedule
    count=0
    result=Counter()
    for T,w,p,e,E,low,g,G in itineraries():
        first=Counter()
        # Integrate (t-s)_+ over t in [0,x], x in [p,p+1], split by the
        # number of readings at or before t. The last t-cell is triangular.
        for i,s in e:
            for t in range(s,p+1):
                m=sum(r<=t for b,r in e)
                if m>2:continue
                first[i,s,m]+=(Fraction(t-s,2)+Fraction(1,6) if t==p else t-s+Fraction(1,2))
        second=Counter()
        for A,V,k,y,j in schedule(T,p,e):
            i,s=A[j]
            if y is None:
                a=max(t for b,t in A)+k
                if V:v=min(t for b,t in V)-a-Fraction(1,2)
                else:v=Fraction(1,6) if p==a else p-a
            else:v=Fraction(1,2) if y+k==p else 1
            assert v>0
            second[i,s,len(A)]+=v
        assert first==second
        for (i,s,m),v in first.items():result[code((i,)),m]+=v
        count+=1
    assert count==624 and result=={('d',1):Fraction(245,2),('a',1):Fraction(245,2),
                                  ('a',2):109,('c',2):42,('d',2):241}
    print(count,dict(result))
if __name__=='__main__':volume()
