"""Generate two trial solutions, no assumption of convergence or conditioning."""
from triangle import *
from itertools import combinations
scale=10**22
def basis():
    h=json.loads((here.parent/'density_adjoint4/g.json').read_bytes())
    ids=[bytes.fromhex(x) for x,*_ in h if x]
    assert len(set(ids))==len(ids)==847
    assert all(z.canon(i)==i and z.mom(i)==z.zero and 1<=len(i)<=4 for i in ids)
    return ids
def low(H):
    A=Counter({H:-z.rate(H)*(z.B//500)})
    for j,a in enumerate(H):
        other=H[:j]+H[j+1:]
        for b in range(min(3,len(other))+1):
            for pos in combinations(range(len(other)),b):
                C=bytes(other[i]for i in pos)
                R=z.without(other,pos)
                for n in range(min(4-b,5-len(R))):
                    for P,y in z.vertex(a,C,n):A[z.canon(P+R)]+=y
    return A
def proposal():
    import numpy as np
    S=labels()
    ids=basis()
    loc={v:i for i,v in enumerate(ids)}
    A=np.zeros((len(ids),len(ids)))
    for i,H in enumerate(ids):
        for h,y in low(H).items():
            if h:A[loc[h],i]=y/z.B
    trial=np.linalg.solve(A,np.array([[-float(x[H])for x in S.values()]for H in ids]))
    return [[H.hex(),*[round(float(t)*scale)for t in row]]for H,row in zip(ids,trial)]
if __name__=='__main__':
    v=proposal()
    with (here/'trial.json').open('x')as t:json.dump(v,t,separators=(',',':'));t.write('\n')
