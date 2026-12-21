"""One stationary substitution in all four Wick channels."""
from remerge import *
from math import lcm,isqrt
def one(word,a):
    # One exact D times Wick. a takes a single occurrence.
    rem=word.replace(bytes([a]),b'',1)
    assert len(rem)==len(word)-1
    R=Counter()
    for n in range(4):
        split=Counter(bytes(rem[i] for i in p)for p in c.combinations(range(len(rem)),n))
        for C,t0 in split.items():
            old=rem
            for i in C:old=old.replace(bytes([i]),b'',1)
            for k in range(4-n):
                for w,z in c.vertex(a,C,k):
                    if z:R[bytes(sorted(old+w))]+=z*t0
    return {k:x for k,x in R.items()if x}
def components(n):
    word=bytes(sorted(bytes(slots)+bytes([c.Z])*n))
    Y=[one(word,v)for v in slots[:3]]
    rate=F(c.rate(word),500)
    if n:Y.append(one(word,c.Z))
    P=Counter()
    for v,H in zip([1,1,2,n],Y):
        for w,x in H.items():P[w]+=x*v
    return word,rate,Y,P
def emit(C,S):
    # Each C,S is interval, widths rounded out.
    channels={}
    for n,cn in zip(dn,coeff):
        word,q,y,p=components(n)
        T=[S[i,n]for i in range(3)]
        with_common=lambda j:C[j]+sum(F(c.q[v],250)*z[j]for v,z in zip(slots,T))
        u=with_common(0),with_common(1)
        Hs=[(cn*(a/q),cn*(b/q),d)for (a,b),d in [(u,p)]]
        Hs.extend((-cn*b,-cn*a,d)for (a,b),d in zip(T,y))
        channels[n]=Hs
    den=lcm(*(v.denominator for row in channels.values()for a,b,d in row for v in (a,b)))
    stat=Counter()
    err=Counter()
    for n,row in channels.items():
        for a,b,d in row:
            l=int(a*den)
            w=int((b-a)*den)
            for H,x in d.items():
                k=c.canon(H)
                stat[k]+=l*x
                err[k]+=w*abs(x)
    return stat,err,den*c.B
def norms(stat,err,den):
    raw=Counter()
    for H,u in stat.items():
        if not H:continue
        f=(abs(u)+err[H])**2*c.mul(H)*500**len(H)
        g=prod(c.q[v]for v in H)*len({bytes(sorted(H.translate(t)))for t in c.trans})
        raw[len(H),g,c.rate(H)]+=f
    norm=Counter()
    for (n,g,rate),f in raw.items():
        norm[n]+=F(f,g)
    return {n:v/den**2 for n,v in norm.items()},(stat[b'']-err[b''])/F(den),(stat[b'']+err[b''])/F(den)
if __name__=='__main__':
    C,S,data=build()
    z,x,y=norms(*emit(t.enclose(C),{k:t.enclose(r)for k,r in S.items()}))
    print({k:float(v)**.5*1e6 for k,v in z.items()})
    print(float(sum(z.values()))**.5*1e6,float(x)*1e6,float(y)*1e6)
