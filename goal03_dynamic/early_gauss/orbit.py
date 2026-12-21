"""Real orbit Gram matrix, via signed phase matching of complex Gaussians."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial,prod
from functools import cache
S=3_000_000
M=F('2.974')
b=F('.824')
@cache
def K(x):return 9*sum(t*t for t in x)
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
ball=[x for x in product(range(-3,4),repeat=3) if 0<K(x)<=81]
positive=[x for x in ball if x>neg(x)]
idx={x:i+1 for i,x in enumerate(positive)}
idx.update({neg(x):-i-1 for i,x in enumerate(positive)})
assert len(idx)==122 and M==F(1487,500)
axes=[k for k in ball if K(k)==9]
def charged():
    for a,l in product(axes,repeat=2):
        d=diff(neg(a),l)
        if K(d)==18:yield a,d,d,diff(l,d)

@cache
def force(h):
    # (1.974 - .824²/2) X_h, - .824 X_h, - X_h/2, all at Gperp.
    c=S*(M-1-b*b/2)
    assert c.denominator==1
    yield_rows=[((idx[h],),(int(c),-824*(S//1000),-S//2))]
    for i in ball:
        x=diff(h,i)
        if x in idx:
            c=(S//1000)*(-412+10*(K(i)+K(x)-K(h)))
            yield_rows.append(((idx[i],idx[x]),(c,-S//2,0)))
        for j in ball:
            z=diff(x,j)
            if z in idx:yield_rows.append(((idx[i],idx[j],idx[z]),(-S//6,0,0)))
    return yield_rows

def bins(row,slot):
    # Use the signed Fourier labels, omitting one specified slot.
    left=tuple(idx[x] for i,x in enumerate(row) if i!=slot)
    out=defaultdict(lambda:[0,0,0])
    for modes,v in force(row[slot]):
        record=out[tuple(sorted(modes+left))]
        for i,x in enumerate(v):record[i]+=x
    result=defaultdict(list)
    for modes,v in out.items():
        p=tuple(i for i in modes if i>0)
        n=tuple(-i for i in modes if i<0)
        l=list(p)
        other=[]
        for x in n:
            if x in l:l.remove(x)
            else:other.append(-x)
        result[tuple(other+l)].append((p,n,v))
    return result

@cache
def moment(ks):
    return 1/prod((M+k) for k in ks) if ks else F(1)

def factor(positive_modes):
    k=tuple(sorted(K(positive[i-1]) for i in positive_modes))
    return prod(factorial(v) for v in Counter(positive_modes).values()),k

def run(slot):
    rows=list(charged())
    assert len(rows)==len(set(rows))==24
    first=bins(rows[0],slot)
    mean=[F()]*3
    for p,n,v in first[()]:
        fac,ks=factor(p)
        for i in range(3):mean[i]+=v[i]*fac*moment(ks)/S
    expected=-1/prod(M+K(x) for i,x in enumerate(rows[0]) if i!=slot)
    assert mean==[expected,0,0]
    # By group invariance E(T_i T_j) = E(conj(t_i^fixed) T_j).
    gram=[[Counter() for j in range(3)] for i in range(3)]
    pairs=0
    for row in rows:
        second=bins(row,slot)
        for key in first.keys()&second.keys():
            for (p,n,v),(a,d,w) in product(first[key],second[key]):
                assert sorted(p+d)==sorted(n+a)
                fac,ks=factor(n+a)
                pairs+=1
                for i,x in enumerate(v):
                    for j,y in enumerate(w):
                        if x*y:gram[i][j][ks]+=x*y*fac
    mat=[[sum(v*moment(k) for k,v in cell.items())/(24*S*S) for cell in r] for r in gram]
    assert all(mat[i][j]==mat[j][i] for i,j in product(range(3),repeat=2))
    assert mat[2][2]==1/(48*(M+9)*(M+18)**2*(M+45))
    return mean,mat,pairs

if __name__=='__main__':
    for slot in (0,1,3):
        m,g,n=run(slot)
        print(slot,m,n,[[float(x) for x in y] for y in g])
