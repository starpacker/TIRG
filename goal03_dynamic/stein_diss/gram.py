"""Column shell Gram certificates for the Wick coefficients of ||M P||^2."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein'))
from noise import *
def form_gram(projected=False):
    n=len(S)
    idx={x:i for i,x in enumerate(S)}
    k=[K(x) for x in S]
    bins=defaultdict(list)
    for a,x in enumerate(S):
        for b,y in enumerate(S):
            bins[sub(x,y)].append((a,b))
    addK=[[K(add(x,y)) for y in S] for x in S]
    vec=[defaultdict(lambda:[0]*len(keys)) for _ in range(5)]
    counts=[0]*3
    for t,G in bins.items():
        kt=K(t)
        g=len(G)
        split=defaultdict(list)
        for a,b in G:
            if projected and (a==61 or b!=61):continue
            row=[fixed(-e1/q(k[a]),F(1)) if not kt else 0,
                 linear(k[a],k[b],kt) if kt in ns else 0]
            row.extend(quadratic(k[a],k[b],k[i],k[j],addK[b][i],addK[b][122-j],not kt) for i,j in G)
            split[keys.index(k[b])].append(row)
        if not split:continue
        counts[0]+=g*int(not kt)
        counts[1]+=g*int(kt in ns)
        counts[2]+=g*g
        labels=[[tuple(sorted((i,122-j,122-a,b))) for a,b in G] for i,j in G]
        for h,rows in split.items():
            X=np.array(rows,dtype=np.int64)
            assert g<=123 and g*10**16<2**63
            B=(X.T@X).tolist()
            vec[0][()][h]+=B[0][0]+B[1][1]
            if not kt:vec[1][(61,)][h]+=2*B[0][1]
            if kt in ns:
                l=idx[t]
                vec[2][tuple(sorted((l,122-l)))][h]+=B[1][1]
            for o,(i,j) in enumerate(G,2):
                row=B[o]
                vec[0][()][h]+=2*row[o]
                vec[2][tuple(sorted((i,122-i)))][h]+=4*row[o]+2*row[0]
                if kt in ns:
                    vec[3][tuple(sorted((122-l,i,122-j)))][h]+=2*row[1]
                    if i==l:vec[1][(61,)][h]+=4*row[1]
                for label,z in zip(labels[o-2],row[2:]):
                    vec[4][label][h]+=z
    stats=json.loads((here.parent/'stein/noise.json').read_bytes())
    if not projected:assert counts==stats['size']
    res=[]
    for d,entry in enumerate(vec):
        Q=[[0]*len(keys) for _ in keys]
        for t,a in entry.items():
            w=mult(t)
            for i,x in enumerate(a):
                for j,y in enumerate(a):
                    Q[i][j]+=x*y*w
        if not projected:assert F(sum(map(sum,Q)),factorial(d)*scale**4)==F(stats['squared'][d])
        res.append(Q)
    return dict(shells=keys,scale=scale,counts=counts,gram=res)
if __name__=='__main__':print(json.dumps(form_gram()))
