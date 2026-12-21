"""Joint high moment of W and its gradient with direction-dependent dissipation."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import ceil,factorial
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'force_cv'))
import costs as c
from costs import down,up,ub,lb,mass,eps,times,ks,qs,np
orders=tuple(map(F,(6,8,10,12,14)))
c.rate=rate=F('.102')
c.shift=F(1)

def cone(X,t,b,r):
    if not t:
        return down(X[16]-ub(eps)),F()
    gap=81*F('.0006')*(1/(1-24*b)-1/F('.88'))
    delta=gap+F('.02')*(F('1.529')+1/r)*t
    return down(X[18]-ub(eps+delta)),delta*mass-1-F('.02')*r*t

def row(X,Y,j):
    if j<0:
        c.orders=orders
        yield from c.row(X,Y,j)
        return
    t=F(j,16)
    def poly(lo,hi):
        x=Y[hi]
        for i in range(hi-1,lo-1,-1):
            x=up(Y[i]+up(float(t)*x)) if t else Y[i]
        return x
    Q=poly(7,12)
    Q2=up(Q*Q)
    hs=poly(13,15)
    op=up(Y[6]+up(float(t)*up(Y[14]+up(float(t)*Y[15])))) if t else Y[6]
    choices=[]
    settings=[('.005','2')] if not j else [('.021','1'),('.030','2')]
    for b,r in settings:
        b=F(b)
        f,u=cone(X,t,b,F(r))
        v=down(f-ub(rate))
        assert v.min()>0
        for g in (F('.25'),F('.50'),F('.68'),F('.82')):
            rem=down(lb(g)*v)
            delta=down(v-rem)
            A=down(down(lb(mass)*rem)+lb(u+rate*(mass-1)))
            offset=up(Q2/down(4*delta))
            choices.append((A,offset,b))
    for p in orders:
        C=up(up(hs*hs)+up(ub(p-2)*up(op*op)))
        cost=np.inf
        for A,U,b in choices:
            cost=np.minimum(cost,c.cap(p,b,A,up(C+U)))
        assert np.min(cost)>0 and np.isfinite(cost).all()
        vals=-np.partition(-cost,ks)[ks]
        yield p,[ceil(F(float(z))*10**15) for z in vals]

def main():
    assert __debug__
    c.risk()
    source=here.parents[1]/'goal03r21/static.npy'
    assert sha256(source.read_bytes()).hexdigest()=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    X=np.ascontiguousarray(np.load(source,allow_pickle=False).T)
    assert X.shape==(19,c.n) and np.min(X[6:16])>0
    assert down(np.min(X[18])-ub(eps+F('.119')))>ub(F('.479'))
    Y=up(X+ub(eps))
    ranks={p:[] for p in orders}
    for j in times+[-1]:
        for p,row0 in row(X,Y,j):
            ranks[p].append(row0)
    n=len(ks)*(len(times)+1)*len(orders)
    assert n/sum(F(20**i,factorial(i)) for i in range(100))<F('.000030')
    bounds={str(p):c.integrated(p,ranks[p]) for p in orders}
    return dict(orders=len(orders),checks=n,extra_risk='0.000030',
                rate=str(rate),shift='1',bounds=bounds,t_16=times,k=ks,
                q_1e4=qs,rank_1e15={str(p):v for p,v in ranks.items()})
if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))
