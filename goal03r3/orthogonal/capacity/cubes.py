"""Floating scan for direct holomorphic/charge-three chaos bounds."""
from estimate import *
from cubic import K,I,add,sub
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'weakdual'/'excess'))
from chaos import matches
def diagrams(order,t):
    @lru_cache(None)
    def one(seq):
        if not seq:return 1
        def pick(i):
            j=seq.index(i)
            return (t if i in (1,2) else 1)*sum(n*one(rest) for rest,n in matches(seq[:j]+seq[j+1:],i))
        return min(pick(i) for i in set(seq))
    return one((3,)*order)/6**(order/2)
def table(delta):
    D={k:1/(q+delta) for k,q in K.items()}
    z=.19085*np.exp(.5*sum(np.log1p(delta/q) for q in K.values()))
    fee=np.exp(1.5*delta**2)/z
    H=sum(D.values())
    print('delta, fee, H',delta,fee,H)
    B={}
    for a,x in D.items():
        for b,y in D.items():
            k=add(a,b)
            B[k]=B.get(k,0)+x*y
    for k in I:
        power=np.array([B[sub(k,p)]*v for p,v in D.items()])
        sig2=power.sum()/6
        t=np.sqrt(power.max()/power.sum())
        u=(sig2**.5)
        vals=[u*(fee*diagrams(p,t))**(1/p) for p in (4,6,8,10,12)]
        print(k,'sigma,t,norms',u,t,vals)
if __name__=='__main__':
    for d in (.6,1.,1.3,1.6,2.,2.5):table(d)
