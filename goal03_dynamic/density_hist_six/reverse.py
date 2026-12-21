"""Reverse fixed six-leg outputs directly in the full field, without reduced-camera symmetry."""
from verify import *
from itertools import combinations_with_replacement
from math import factorial

def key(H):
    t=0
    for j in H:t=t*128+j
    return t
@cache
def targets():
    labels,count=stored()
    idx=dict()
    for i,h in enumerate(labels):
        z=bytes(h).count(61)
        if z in (0,1,2,3,4,6):
            idx.setdefault(z,i)
    chosen=set(idx.values())
    for name in 'AB':
        tables=np.frombuffer(read_bin(name),np.uint64).reshape(2,len(count),4)
        for data in tables:
            z=max(range(len(labels)),key=lambda i:abs(pair(data[i].tobytes())[0]))
            chosen.add(z)
    return sorted(chosen)
@cache
def all_t():
    lists={}
    for d in range(4):
        for T in combinations_with_replacement(range(123),d):
            lists.setdefault((d,total(T)),[]).append((bytes(T),M.fact(T)))
    return lists
@cache
def candidates(h):
    # Unordered B plus its complement -C. Distinct subwords select a monomial decomposition.
    d=[]
    for j in range(7):
        for B in set(combinations(h,j)):
            a=bytes(B)
            c=h
            for i in B:c=c.replace(bytes([i]),b'',1)
            c=bytes(122-i for i in c)
            p=tuple(-v for v in total(B))
            for r in range(min(j,6-j)+1):
                x=[];y=[];q=[]
                for T,mt in all_t().get((r,p),()):
                    u=bytes(sorted(T+a));v=bytes(sorted(T+c))
                    m=M.fact(u)*M.fact(v)//(M.fact(a)*M.fact(c)*mt)
                    x.append(key(u));y.append(key(v));q.append(m)
                if q:d.append((len(u),len(v),np.array(x,np.int64),np.array(y,np.int64),np.array(q,np.int64)))
    return d
def lookup(data):
    rows=[]
    for h,v,e in data:
        keys=np.zeros(len(v),np.int64)
        for i in range(h.shape[1]):keys=keys*128+h[:,i]
        rows.append((np.r_[keys,np.int64(1<<61)],np.r_[v,np.int32(0)],np.r_[e,np.int32(0)]))
    return rows
def fetch(row,k):
    a,v,e=row;idx=np.searchsorted(a,k);mask=a[idx]==k
    return (v[idx]*mask).astype(np.int64),(e[idx]*mask).astype(np.int64)
def reverse(d,rows):
    x=0;e=0
    for l,m,a,b,n in d:
        v,t=fetch(rows[l],a);w,u=fetch(rows[m],b)
        sel=np.flatnonzero((t+abs(v))*(u+abs(w)))
        for i in sel:
            z,k,y,r,f=map(int,(v[i],t[i],w[i],u[i],n[i]))
            x+=z*y*f;e+=(abs(z)*r+abs(y)*k+k*r)*f
    return x,e
def run(cam,sign):
    rows=lookup(inputs(cam,sign))
    labels,count=stored()
    data=np.frombuffer(read_bin(cam),np.uint64).reshape(2,len(count),4)[int(sign==-1)]
    num=0
    for h in targets():
        images0=images(bytes(labels[h]))
        assert len(images0)==count[h]
        v=e=0
        for word in images0:
            a,b=reverse(candidates(word),rows)
            v+=a;e+=b;num+=1
        assert (v,e)==pair(data[h].tobytes()),(cam,sign,h,v,e,pair(data[h].tobytes()))
    print(cam,sign,len(targets()),num,flush=True)
if __name__=='__main__':
    for cam in 'AB':
        for sign in (1,-1):run(cam,sign)
