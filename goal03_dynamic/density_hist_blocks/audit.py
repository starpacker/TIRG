"""Sparse closure case. Compare native parity slices with direct labelled sums."""
import cap
from three import *
from four import quad,extract
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement
def orient(w,g):return tuple(sorted(maps[g][i]for i in w))
def star(d):
    ids=[i for i,(a,b,c)in enumerate(M.K)if a*a+b*b+c*c<=1 or a==b and abs(a)==1 and c==0]
    words=[h for h in combinations_with_replacement(ids,d)if not any(map(sum,zip(*(M.K[i]for i in h))))]
    def value(h):return 3+sum((j+2)*i for j,i in enumerate(min(orient(h,p)for p in range(4))))
    return np.array(words,np.uint8),np.array(list(map(value,words)),np.uint32)
def labels(k):return P(*map(sum,zip(*(M.K[i]for i in k))))if k else 0
def split(H,n):
    for a in combinations(range(len(H)),n):
        yield tuple(H[i]for i in a),tuple(i for j,i in enumerate(H)if j not in a)
def make_reader(tmp):
    data={d:star(d)for d in range(2,7)}
    angles=set(orientations().values())
    with block()as api:
        for d,(h,v)in data.items():api.make(d,len(h),h.ctypes.data,v.ctypes.data)
        np.savez_compressed(tmp/'K_x.npz',**{f'a{g}_{r}':harvest(api,g,r)for g in angles for r in range(3)})
    with triple()as api:
        for d in range(3,7):
            h,v=data[d]
            if d==3:
                # Exercise packed splitting on the invariant all-zero label.
                v[np.flatnonzero((h==61).all(axis=1))[0]]+=1<<22
            api.make3(d,len(h),h.ctypes.data,v.ctypes.data)
        dst=np.zeros((8,216,216,2),np.uint64)
        api.table3out(comp,dst.ctypes.data)
        w=integers(dst)
        t3={g:by_angle(w,g).tolist()for g in angles}
        (tmp/'K_x3.gz').write_bytes(gzip.compress(json.dumps(t3).encode()))
    with quad()as api:
        np.savez_compressed(tmp/'K_x4.npz',**{f'g{g}':extract(api,data,g)for g in angles})
    prev=cap.here0
    cap.here0=tmp
    try:return cap.entries('K','x')
    finally:cap.here0=prev
@cache
def direct(d,r,e):
    T=defaultdict(Counter)
    h,v=star(d)
    if d==r==3:v[np.flatnonzero((h==61).all(axis=1))[0]]+=1<<22
    for H,V in zip(h,v):
        for a,u in split(tuple(map(int,H)),r):T[u][a]+=int(V)
    tab=defaultdict(Counter)
    for u,v in T.items():
        c=Counter(labels(s)for s,t in split(u,e))
        for a,b in product(v,repeat=2):
            val=M.fact(u)*v[a]*v[b]
            for i,w in c.items():
                tab[a,b][i]+=val*w
    return tab
def joint(a,b,r,e,f,g):
    v=np.zeros((8,8,8),object)
    D=direct(b,r,f)
    for (x,y),row in direct(a,r,e).items():
        w=D.get((orient(x,g),orient(y,g)))
        if not w:continue
        z=labels(x)
        for i,j in product(row,w):v[z,i,permute(inverse(g),j)]+=row[i]*w[j]*M.fact(x)*M.fact(y)
    return v
def run():
    with tempfile.TemporaryDirectory()as td:
        pp=make_reader(Path(td))
    count=Counter()
    for r in range(7):
        for a,b in ((6,6),(6,5),(5,5),(6,4),(4,3),(5,2),(3,3)):
            if min(a,b)<r:continue
            for e,f in {(0,b-r),(a-r,0),((a-r)//2,(b-r+1)//2),(max(0,a-r-1),min(1,b-r))}:
                for g in (0,1,5,8,13,16,18,24,32,40):
                    assert np.array_equal(pp(a,b,r,e,f,orientations()[g]),joint(a,b,r,e,f,g)),(a,b,r,e,f,g)
                    count[r]+=1
    print(dict(count),sum(count.values()))
if __name__=='__main__':run()
