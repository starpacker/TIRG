"""Independent verification of all Galerkin degree contractions on three small finite sums."""
from check import *
from close import trial,word,contract,library,hdtype
from five import table,index5
def validate(apply,apply5,api6,orbit,ops,g,E):
    S0=set(z.legs)|{z.zero}
    S={idx[z.image(k)[j]]for j in f.stab(E)for k in S0}
    S|={122-i for i in S}
    A=pressure(S)
    e=tuple(idx[k]for k in E)
    p=-sum(f.ix[k] for k in e)
    words=[]
    for n in range(1,8):
        for H in combinations_with_replacement(sorted(S),n):
            if np.all(f.ix[list(H)].sum(axis=0)==p):
                words.append(H)
    data=np.zeros(len(words),dtype=hdtype)
    ref=np.zeros((8,5))
    fifth=np.zeros(10745)
    sixth=Counter()
    def axis(H):return min(tuple(sorted(int(g[j])for j in H))for g in sym)
    canonical=cache(axis)
    for i,H in enumerate(words):
        data['n'][i]=len(H)
        data['h'][i,:len(H)]=H
        data['c'][i]=(-1)**i*(i%7+1)
        for O,w in A(H).items():
            if len(O)>6+len(e):continue
            for R,m,v in labels(O,e):
                if len(R)<=4:ref[len(H),len(R)]+=w*v*data['c'][i]*(g[word(R[:-1])]if R else 1.)
                if len(R)==5:
                    key=word(R[:-1])
                    h=((key*2654435761)&0xffffffff)>>12
                    while orbit[h,0]!=key:h=(h+1)&1048575
                    fifth[orbit[h,1]]+=w*v*data['c'][i]
                if len(R)==6:sixth[canonical(R)]+=w*v*data['c'][i]
    test,calls=contract(apply,E,g,subset(S,ops),data)
    err=np.max(abs(test-ref))
    assert err<2e-11
    row=np.zeros_like(fifth)
    contract(apply5,E,g,subset(S,ops),data,orbit,row)
    err5=np.max(abs(row-fifth))
    assert err5<2e-9
    assert api6.setup6(ct.c_void_p(sym.ctypes.data))==1
    u=np.zeros(165966)
    hh=np.zeros((len(u),6),np.uint8)
    contract(api6.apply,E,g,subset(S,ops),data,low=u)
    count=api6.dump6(ct.c_void_p(hh.ctypes.data))
    assert count==len(sixth)
    err6=max(abs(v-sixth[tuple(k)]) for v,k in zip(u[:count],hh))
    assert err6<2e-9
    print(code(E),len(words),calls,err,err5,err6)
if __name__=='__main__':
    g=trial();ops=raw()
    keys,_=table();orbit=index5(keys)
    with library() as api,library(True) as api5,library(sixth=True)as api6:
        for E in groups():
            if code(E)in {'ddc','da','d'}:validate(api,api5,api6,orbit,ops,g,E)
