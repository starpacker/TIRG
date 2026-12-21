"""Single fixed transverse generator forcing cost. Reuses only archived static columns."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from math import ceil,factorial
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'force_cv'))
import costs as c
from costs import up,ub,eps,times,ks,qs,np,n
orders=6,8,10,12
delta=F('.12')
def main():
    assert __debug__
    c.risk()
    source=here.parents[1]/'goal03r21/static.npy'
    digest=sha256(source.read_bytes()).hexdigest()
    assert digest=='73b9b76ecb342657418d1a127586a0ad92937d76473718a4a3f1c1f9cfb6ecbf'
    X=np.ascontiguousarray(np.load(source,allow_pickle=False).T)
    assert X.shape==(19,n) and np.min(X[6:16])>0
    Y=up(X+ub(eps))
    ranks={p:[] for p in orders}
    for j in times:
        t=j/16
        def poly(cols):
            x=Y[cols[-1]]
            for i in reversed(cols[:-1]):
                x=up(Y[i]+up(t*x)) if t else Y[i]
            return x
        def sq(x):return up(x*x)
        R2=sq(poly(range(7,13)))
        N2=sq(poly((13,14,15)))
        n2=sq(poly((6,14,15)))
        for p in orders:
            H=up(up(N2+up((p-2)*n2))+up(ub(1/(4*delta))*R2))
            moment=H
            for i in range(p//2-1):
                moment=up(moment*H)
            assert np.isfinite(moment).all() and moment.min()>0
            vals=-np.partition(-moment,ks)[ks]
            ranks[p].append([ceil(F(float(z))*10**15) for z in vals])
    count=len(times)*len(ks)*len(orders)
    assert count/sum(F(20**i,factorial(i)) for i in range(100))<F('.000024')
    # Reuse the t=8 upper rank itself for the power-law extension.
    # c.integrated(p0,rows) uses exponent 2p0+4. Need exponent 5p here.
    assert times[-1]==128
    bounds={p:c.integrated((5*p-4)//2,ranks[p]+[ranks[p][-1]]) for p in orders}
    return dict(checks=count,extra_risk='0.000024',sha256=digest,
                delta=str(delta),bounds=bounds,t_16=times,k=ks,q_1e4=qs,rank_1e15=ranks)
if __name__=='__main__':
    print(json.dumps(main(),separators=(',',':')))
