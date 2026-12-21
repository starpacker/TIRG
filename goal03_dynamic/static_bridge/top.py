"""Unique eight-leg channel with four zero modes in the stationary reduction."""
from reduced import *
def channel(C):
    pieces=[Counter() for j in range(3)]
    for p,c in C.items():
        X=tuple(k for k,x in zip(legs,p) if x>0)
        Y=tuple(k for k,x in zip(legs,p) if x>1)
        Q=rate(legs)
        # a late dynamic insertions, b earlier dynamic, then 2-a-b stationary ones.
        for a in range(3):
            for b in range(3-a):
                f=c*prod(-F(len(Y),2)-F(n,3) for n in range(a))
                f*=prod(-F(len(X),2)-F(n,3) for n in range(a,a+b))
                f*=prod((-2-F(n,3))/(Q+2*m*n) for n in range(a+b,2))
                r=tuple(rate(X)+2*m*n for n in range(a,a+b+1))
                t=tuple(rate(Y)+2*m*n for n in range(a+1))
                pieces[a+b][r,t]+=f
    return pieces
def run():
    C,W,_=groups()
    pieces=channel(C)
    p=Counter()
    for t in pieces:p.update(t)
    assert contact(p)==0
    rows=[evaluate(W,t,contact(t)) for t in pieces]
    ans=evaluate(W,p,F())
    assert F(ans['finite_minus_zero'][0])<=sum(F(z['finite_minus_zero'][1]) for z in rows)
    assert F(ans['finite_minus_zero'][1])>=sum(F(z['finite_minus_zero'][0]) for z in rows)
    return dict(grouped_by_dynamic_insertion_count=rows,sum=ans)
if __name__=='__main__':print(json.dumps(run(),indent=1))
