"""Check oriented marked D and fixed D_i contraction against ordered coordinate products."""
from test import *
from check import pressure,subset,labels,match
from itertools import product,combinations_with_replacement
def decode(x):
    H=[]
    while x:H.append(x%128-1);x//=128
    return tuple(reversed(H))
def choices(api,E,marker,ops):
    i=E[marker]
    rem=E[:marker]+E[marker+1:]
    S={idx[z.image(k)[j]]for j in f.stab((i,))for k in set(z.legs)|{z.zero}}
    S|={122-k for k in S}
    tr=subset(S,ops)
    A=pressure(S)
    def words(e):
        target=-f.ix[[idx[b]for b in e]].sum(axis=0)
        for n in range(1,5):
            for H in combinations_with_replacement(sorted(S),n):
                if np.all(f.ix[list(H)].sum(axis=0)==target):yield H
    H=list(words(E))
    src=np.zeros(len(H),hdtype)
    for n,v in enumerate(H):
        src[n]['n']=len(v)
        src[n]['h'][:len(v)]=v
    args=mark_args(E,i,tr)
    buf=np.empty(500000,dtype=emitrow)
    m=api(len(H),3,len(rem),len(args[1]),len(buf),*(v.ctypes.data for v in (*args,src,buf)))
    assert m>=0
    exact=Counter();fast=Counter()
    for k,(num,mask)in enumerate(zip(buf['row'][:m],buf['id'][:m])):
        fast[int(num),int(mask)%4,decode(int(mask)//4)]+=buf['v'][k]
    for n,v in enumerate(H):
        for y,a in A(v).items():
            for t,flags,b in labels(y,tuple(idx[k]for k in rem)):
                if len(t)>3:continue
                mask=sum((1-r)<<j for j,r in enumerate(flags))
                hit=min(canon(int(g[j])for j in t)for g in args[1])
                exact[n,mask,hit]+=a*b
    diff=max(abs(fast[t]-exact[t])for t in fast.keys()|exact.keys())
    G=list(words((i,)))
    G=[t for t in G if len(t)<=3]
    ids,M=prop(api,fixed(i,tr),G,i,True)
    ref=Counter()
    for d in range(1,4):
        for Q in product(sorted(S),repeat=d):
            j=tuple(f.ms[u]for u in Q)
            if z.total(j)!=i:continue
            w=f.lin if d==1 else -.412-.18*z.dot(*j) if d==2 else -1/6
            for n,h in enumerate(G):
                for t,b in match(h,Q):
                    hit=min(canon(int(g[k])for k in t)for g in sym)
                    ref[n,hit]+=w*b
    tab={(j,decode(int(ids[k]))):a for k,j,a in zip(M.tocoo().row,M.tocoo().col,M.tocoo().data)}
    d2=max(abs(tab.get(u,0.)-ref[u])for u in ref.keys()|tab.keys())
    print(code(E),f.abc[i],len(H),len(G),diff,d2)
    assert max(diff,d2)<1e-10
if __name__=='__main__':
    ops=raw()
    with native()as api:
        for E in groups():
            if code(E)in ('ddc','dc','a'):choices(api,E,0,ops)
