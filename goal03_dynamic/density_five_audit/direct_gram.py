"""Compare selected Gaussian matrices using the unsymmetrized differentiated Wick words."""
from ledger import *
from itertools import permutations
import sys
sys.path.insert(0,str(here.parent/'density_propagate'))
import response as r
c=r.c
def neg(a):return tuple(-x for x in a)
def rot_set(mark,early):
    idx=[m[b]for b in [mark,*early]]
    grp=[]
    for s in product([1,-1],repeat=3):
        for p in permutations(range(3)):
            def transform(k):return tuple(k[j]*v for j,v in zip(p,s))
            if all(transform(k)==k for k in idx):
                grp.append(bytes.maketrans(bytes(range(123)),bytes(c.id0[transform(k)]for k in c.X)))
    return grp
@cache
def pairs(k,d):
    return [(x,y)for x in c.X if x!=zero and (y:=add(m[k],neg(x)))in c.id0
            and y!=zero and x<y and q(x)+q(y)+2974-q(m[k])==d]
def inputs(mark,early,col):
    k,d,j,b=col
    obs=list(Q)
    for a in [mark,*early,k]:obs.remove(a)
    for x,y in pairs(k,d):
        V=[x,y]+[m[a] for a in obs]
        if b:
            if neg(m[b])not in (x,y):continue
            assert m[b]in V[2:]
            V.remove(neg(m[b]))
            V.remove(m[b])
        assert add(tuple(sum(a)for a in zip(*V)),tuple(sum(a)for a in zip(*[m[q0]for q0 in [mark,*early]])))==zero
        yield c.enc([*V,*([zero]*j)])
def select(row):
    mark,early=row['early']
    opts=defaultdict(dict)
    for i,(k,d,j,b)in enumerate(row['cols']):
        u=list(inputs(mark,early,(k,d,j,b)))
        assert u and (not b or len(u)==1)
        opts[k,d,b][j]=i
    pick=[]
    # Two different split roots where possible, plus a pair of different
    # Hermite orders and an explicit contact with its uncontracted parent.
    if any(b for k,d,b in opts):
        k,d,b=min((key for key in opts if key[2]),key=lambda x:len(pairs(*x[:2])))
        pick.extend([opts[k,d,b][5],opts[k,d,0][5]])
        z=next((u for u in opts if u[0]!=k and u[2]),(k,d,b))
        pick.append(opts[z][3])
    else:
        k,d,b=min(opts,key=lambda x:len(pairs(*x[:2])))
        pick.extend([opts[k,d,b][1],opts[k,d,b][5]])
        z=min((x for x in opts if x!=(k,d,b)),key=lambda x:len(pairs(*x[:2])))
        pick.append(opts[z][3])
    return sorted(pick)
def compare(row):
    i,obs=row['early']
    grp=rot_set(i,obs)
    assert len(grp)==row['stabilizer']
    idx=select(row)
    terms=defaultdict(lambda:[0]*3)
    for l,j in enumerate(idx):
        for w in inputs(i,obs,row['cols'][j]):
            # Differentiate AFTER adding all j uniform legs, with all choices explicit.
            for v,x in r.defect(w).items():terms[v][l]+=x
        r.defect.cache_clear()
    total=Counter()
    for w,u in terms.items():
        # <f,Pg> with unprojected left input and averaged right, no orbit representatives.
        img=[bytes(sorted(w.translate(T)))for T in grp]
        n=len(set(img))
        v=[0]*3
        for y in img:
            if y in terms:
                for l,t in enumerate(terms[y]):v[l]+=t
        den=n*prod(q(c.X[i]) for i in w)
        num=10**68*prod(fac(k)for k in Counter(w).values())*1000**len(w)
        price=(num+den-1)//den*n
        for a,x in enumerate(u):
            if x:
                for j,z in enumerate(v[:a+1]):
                    if z:total[len(w),idx[a],idx[j]]+=price*x*z
    old={(n,i,j):v for n,i,j,v in row['lower']if i in idx and j in idx}
    new={k:v*row['grid']//(10**68*c.B**2*len(grp))for k,v in total.items()if v}
    assert old==new,(row['early'],idx,old,new)
    return len(new),sum(i!=j for n,i,j in new),len(terms)
def run():
    m0=read('matrices')
    a,b,c=zip(*(compare(row)for row in m0))
    return dict(groups=len(m0),columns=3*len(m0),entries=sum(a),offdiag=sum(b),direct_words=sum(c))
if __name__=='__main__':print(json.dumps(run(),indent=1))
