"""Gradient-weighted displacement moments, from the original static auxiliary table.
No new draws. Directed IEEE64 arithmetic, with the original column error assumption."""
import sys, json
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import ceil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'review'))
import audit as a
from audit import up,down,ub,lb,eps,slope,mass,np,ks,qs
orders=(4,6,8)
prices={'field':F('.16'),'gradient':F('.23')}

def node(X,Y,j):
    t=F(min(j,64),8)
    def horner(cols):
        y=Y[cols[-1]]
        for i in reversed(cols[:-1]):
            y=up(Y[i]+up(float(t)*y)) if t else Y[i]
        return y
    R=horner(range(7,13))
    R2=up(R*R)
    hs=horner((13,14,15))
    op=horner((6,14,15))
    if not j:
        f=down(X[16]-ub(eps))
        u=F(0)
    else:
        f=down(X[18]-ub(eps+slope*t))
        u=-1+(slope*mass-F('.04'))*t
    assert f.min()>.26
    for key,price in prices.items():
        b=F('.005')
        base=price if key=='field' else F()
        rate=price if key=='gradient' else F()
        choices=[]
        if j==65:
            b=F('.03')
            choices.append((lb(-2-F('.011')*84-base-81*rate),up(21*R2)))
        else:
            for z in (7,14,22,31):
                frac=F(z,40)
                rem=down(lb(1-frac)*f)
                if rate:
                    # Cap Young's parameter so that the gradient charge fits.
                    rem=np.maximum(rem,ub(rate))
                delta=down(f-rem)
                assert delta.min()>0
                A=down(down(lb(mass)*rem)+lb(u-base))
                choices.append((A,up(R2/down(4*delta))))
        for p in orders:
            C=up(up(hs*hs)+up((p-2)*up(op*op)))
            result=np.inf
            for A,off in choices:
                # a.cap contains a factor 1/.12, safely rescale to 1/price.
                result=np.minimum(result,up(ub(a.lam/price)*a.cap(p,b,A,up(C+off))))
            assert np.min(result)>0 and np.isfinite(result).all()
            yield key,p,-np.partition(-result,ks)[list(ks)]

def adj(x):
    return F(ceil(F(float(x))*10**15),10**15)
def main():
    assert __debug__
    src=here.parents[1]/'goal03r21'/'static.npy'
    assert sha256(src.read_bytes()).hexdigest()=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    X=np.ascontiguousarray(np.load(src,allow_pickle=False).T)
    assert X.shape==(19,a.n) and X.dtype==np.float64 and np.min(X[6:16])>0
    assert down(np.min(X[18])-ub(eps+F('.119')))>ub(F('.479'))
    Y=up(X+ub(eps))
    a.constants()
    a.risk()
    count=len(ks)*66*len(orders)*len(prices)
    assert count*F('1.524e-8')<F('.00005432')
    table={key:{p:[] for p in orders} for key in prices}
    for j in range(66):
        for key,p,x in node(X,Y,j):
            table[key][p].append([adj(v) for v in x])
    costs={}
    for key in prices:
        costs[key]={}
        for p,rows in table[key].items():
            proof=a.integral(p,rows,F(1000))
            v=F(proof['integral_ceil_1e13'],10**13)+F(proof['tail_ceil_1e25'],10**25)
            costs[key][p]=str(F(ceil(v*10**10),10**10))
            print(key,p,float(F(costs[key][p])),file=sys.stderr,flush=True)
    return dict(cases=count,new_conditional_risk_upper='0.00005432',costs=costs,k=ks,q_milli=qs,
                scale='1e-15',rank_units={key:{p:[[int(u*10**15) for u in row] for row in rows]
                for p,rows in T.items()} for key,T in table.items()})
if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))
