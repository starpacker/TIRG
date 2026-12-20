"""One exact Gaussian mean in the scalar static remainder only."""
from math import factorial,prod
from fractions import Fraction as F
import json
import finite as f
from static_price import e1,fmt
from moments import coeff,q,K,DEN,ball
assert __debug__


def main():
    e0=f.g*sum(F(k)/u for k,u in zip(K,q))-f.beta*(1+sum(1/u for u in q)/2)-f.beta**3/6
    cols=2,3,4,6
    D=[[F(0),F(0)] for _ in range(6)]
    for M,n,*v in coeff['rows']:
        d=len(M)
        if not 1<=d<=4:
            continue
        C=[F(sum(v[2*i+x] for i in cols),DEN) for x in (0,1)]
        z=0
        for i,T in f.choose(M):
            if d==1:
                assert K[i]==0
                b=e0
            elif d==2:
                b=e1
            elif d==3:
                b=f.vertex(*(ball[r] for r in T))
            else:
                b=F(-1,6)
            z+=q[i]*b
        z*=F(factorial(d-1))/(sum(q[i] for i in M)*prod(q[i] for i in M))
        D[d]=[a+b for a,b in zip(D[d],sorted(z*c for c in C))]
    def show(pair):
        return [fmt(pair[0]),fmt(pair[1],-1)]
    return {'scope':'trial_QA only, finite minus origin. One static Gaussian term; no dynamic terms.',
            'by_wick_degree':{d:show(D[d]) for d in range(1,6)},
            'gamma_D_R0_P':show([sum(x) for x in zip(*D)])}


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
