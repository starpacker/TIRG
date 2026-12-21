"""Independent sparse-index audit on the 3-axis signed unit star including zero."""
from low import *
from fifth import orbits,fifth
from collections import Counter
from itertools import combinations
def tc():
    ids=[i for i,v in enumerate(M.K)if sum(x*x for x in v)<=1]
    z=[]
    for d in range(7):
        H=[h for h in combinations_with_replacement(ids,d)if not any(map(sum,zip(*(M.K[i]for i in h))))]
        def x(h):
            a=min(tuple(h),tuple(122-v for v in h[::-1]))
            return sum((j+1)*(i-60)for j,i in enumerate(a))%73-36
        z.append((np.array(H,np.uint8),np.array([x(h)for h in H],np.int32),
                  np.array([abs(x(h))%7 for h in H],np.int32)))
    return z
def direct(data):
    v=[(bytes(h),int(x),int(e)) for H,X,E in data for h,x,e in zip(H,X,E)]
    out=Counter();rad=Counter()
    for (h,x,t),(g,y,u)in product(v,repeat=2):
        for a in combinations_multi(h,g):
            r=len(a);n=len(h)+len(g)-2*r
            if not 1<=n<=5:continue
            m=1
            b=bytes(h);c=bytes(g)
            for j,l in Counter(a).items():
                k=122-j
                m*=comb(h.count(j),l)*comb(g.count(k),l)*fac(l)
                b=b.replace(bytes([j]),b'',l)
                c=c.replace(bytes([k]),b'',l)
            tag=bytes(sorted(b+c))
            out[tag]+=m*x*y
            rad[tag]+=m*(abs(x)*u+abs(y)*t+t*u)
    return out,rad
def combinations_multi(h,g):
    c=Counter(h)&Counter(122-i for i in g)
    keys=tuple(c)
    for values in product(*(range(c[i]+1)for i in keys)):
        yield b''.join(bytes([j])*k for j,k in zip(keys,values))
def run():
    data=tc()
    exact,error=direct(data)
    with native()as lib:
        a=solve(lib,data)
    for d in range(1,5):
        for h in combinations_with_replacement(range(123),d-1):
            k=tuple(-sum(M.K[i][j]for i in h)for j in range(3))
            if k not in M.idx or (h and M.idx[k]<h[-1]):continue
            z=bytes(h+(M.idx[k],))
            p=(d-1)*330000+sum(comb(v+i,i+1)for i,v in enumerate(h))
            assert int.from_bytes(a[p,:2].tobytes(),'little',signed=True)==exact[z]
            assert int.from_bytes(a[p,2:].tobytes(),'little')==error[z]
    with native('fifth.c')as lib:
        mapping,labels=orbits()
        table=fifth(lib,data)
    xc=[0]*len(table)
    ec=[0]*len(table)
    for h,v in exact.items():
        if len(h)!=5:continue
        j=mapping[sum(comb(i+m,m+1)for m,i in enumerate(h[:4]))]
        assert j>=0
        xc[j]+=v
        ec[j]+=error[h]
    assert xc==[r[2]for r in table] and ec==[r[3]for r in table]
    print('star input',list(map(lambda x:len(x[0]),data)),'output',len(exact))
if __name__=='__main__':run()
