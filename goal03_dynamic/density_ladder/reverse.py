"""Independent backward check: recover complete word coefficients, then cut slots."""
from products import *
def reverse(A,B,bank):
    d=len(A)+len(B)
    full={canon(bytes(sorted(A+b))) for b in orbit(B)}
    l=h=cuts=0
    for H in full:
        a=b=0
        for word in orbit(H):
            for r in ((3,) if d==8 else (2,3)):
                for U in set(bytes(x)for x in combinations(word,r)):
                    stem=word
                    for i in U:stem=stem.replace(bytes([i]),b'',1)
                    v=bank.get(stem,{}).get(rate(U))
                    if v is None:continue
                    k=fac(r)//multiplicity(U)
                    a+=v[0]*k;b+=v[1]*k
        if a==b==0:continue
        for slots in combinations(range(d),len(A)):
            x=bytes(H[i]for i in slots)
            if mom(x)or canon(x)!=A:continue
            y=bytes(H[i]for i in range(d)if i not in slots)
            if canon(y)==B:
                cuts+=1
                l+=a;h+=b
    return l,h,len(full),cuts
def check(d,M):
    bank=atoms(d)
    take={}
    for (a,b),(l,u) in M.items():
        key=a.count(Z),b.count(Z),a==b
        major=max(abs(l),abs(u))**2*weight(a)*weight(b)
        if key not in take or major>take[key][0]:take[key]=major,a,b
    rows=[]
    for _,a,b in sorted(take.values()):
        l,h,n,k=reverse(a,b,bank)
        assert (l,h)==M[a,b]
        rows.append([a.hex(),b.hex(),l,h,n,k])
    return rows
if __name__=='__main__':
    x={}
    for d in (7,8):
        n,M=matrix(d)
        x[str(d)]=check(d,M)
    record('reverse',x)
