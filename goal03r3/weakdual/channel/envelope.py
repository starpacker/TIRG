"""Upper bound for the one-field variation. Interval grid, no empirical cutoffs."""
from mpmath import iv
from itertools import product
from collections import Counter
R=iv.mpf
def verify(C='16'):
    old=iv.dps
    iv.dps=39
    try:
        rate=R('.0075')
        assert iv.exp(-16*rate)>R('.886')
        assert iv.exp(-15*rate)*R('.49975')>R('.446')
        t=R('.014272')
        C=R(C)
        shell=[v for v in product(range(-3,4),repeat=3) if sum(i*i for i in v)==5]
        pairs=Counter(tuple(a+b for a,b in zip(x,y)) for x in shell for y in shell)
        del pairs[(0,0,0)]
        assert len(shell)==24 and max(pairs.values())<=6
        K=R(45)**R('.25')
        Kh=R(7)**R('.25')
        assert iv.log(R(32))<R('3.5')
        sy=t*(12*R('3.5')+R('.13')*R('3.5')*R('56.5'))
        def price(c):
            s=R('.04425')+2*c+t*(R('.0140625')+c)
            return sy+16*(9*s+C*s**2)
        D=65
        upper=R(0)
        # Evaluate upper of every rectangle. Second axis = high shell amplitude.
        shifts=[]
        for j in range(6*D):
            h=R(j)/D
            shifts.append((R('.5')+R('.5')*R('.90')**12*iv.exp(R('2.33')*h*h)).a)
        for i in range(6*D):
            y=R(i+1)/D
            w=iv.exp(R('.3')*y*y-(R(i)/D)**4/24)
            for j in range(i+1):
                h=R(j+1)/D
                b=iv.sqrt(y*y-(R(j)/D)**2)
                d=min((K*b).b,(y+Kh*h).b)
                diff=K*min((y**3+d**3).b,((y*y+y*d+d*d)*Kh*h).b)/6+b*h*h
                c=R('.00375')*(15+diff)
                worst=(w*price(c)/shifts[j]).b
                if worst>upper:
                    upper=worst
                    arg=(i,j)
        # All terms of the bound have degree <=6 at fixed exponential.
        z=R(6)
        assert R('.6')*z**2-z**4/6+6<0
        tail=2*iv.exp(R('.3')*z**2-z**4/24)*price(R('.00375')*(15+R('8.05')*z**3))
        assert tail<upper
        print('envelope, arg, grid',upper,arg,D,'far',tail.b,flush=True)
        assert upper<110
        print('ok, C',C)
        return upper
    finally:iv.dps=old
if __name__=='__main__':verify()
