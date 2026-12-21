"""Exact scalar reverse query, independent of the force packet, time-power grid and C hash."""
from same import *
from collections import defaultdict
@cache
def ordered(H):
    H=tuple(H)
    t=prod(fac(a)for a in Counter(H).values())
    return t,prod((old.q[i]for i in H),start=F(1))
def sources(tag):
    W=old.marked(old.Y if tag=='G'else old.X,1)
    X=words('F'if tag=='G'else'G')
    rows=defaultdict(list)
    for L,c in X.items():
        J=neg(L)
        m,q=ordered(J)
        for k in range(min(len(J),3)+1):
            for U in set(combinations(J,k)):
                a=list(J)
                for i in U:a.remove(i)
                rows[tuple(a),k].append((U,c*m/q/ordered(U)[0]))
    result=Counter()
    count=0
    for H,x in W.items():
        L=sum(old.q[i] for i in H)
        for i,R in old.legs(H):
            for b in range(min(len(R),3)+1):
                for S in combinations(range(len(R)),b):
                    C=tuple(R[j]for j in S)
                    A=tuple(h0 for j,h0 in enumerate(R)if j not in S)
                    for k in range(4-b):
                        d=k+b
                        v=x*fac(d)/ordered(C)[1]
                        for U,y in rows.get((A,k),[]):
                            assert all(sum(t[j]for t in U)-sum(t[j]for t in C)==i[j]for j in range(3))
                            if d==2:kernel=F(sum(old.K[t]for t in C+U)-old.K[i],100)-F('.412')
                            else:kernel=[rr.c.S.bias,rr.c.S.lin,None,F(-1,6)][d]
                            result[L]+=kernel*v*y
                            count+=1
    return result,count
def convolution(r):
    # Coefficients of 1/[(1-alpha x)(1-beta x)(1-r x)] by its cubic recurrence
    P,Q,R=a0+b0+r,a0*b0+(a0+b0)*r,a0*b0*r
    vals=[F(),F(),F(1)]
    for j in range(26):vals.append(P*vals[-1]-Q*vals[-2]+R*vals[-3])
    y=h**3*sum((-h)**j*t/fac(j+3)for j,t in enumerate(vals[2:-1]))
    return y,y+h**29*vals[-1]/fac(29)
def calc():
    for k,i in rr.c.id0.items():
        assert encode(k)==rr.c.w[i] and mode(encode(k))==k
    j=convolution(F())
    assert J0[0]<=j[0]<=j[1]<=J0[1]
    raw=Counter()
    expect=0
    for col in 'FG':
        c,n=sources(col)
        print(col,n,len(c),flush=True)
        expect+=n
        for r,t in c.items():raw[r]+=t*(1 if col=='F'else -1)
    lo,hi=[sum(t*convolution(r)[i if t>=0 else 1-i]for r,t in raw.items())/j[1-i]for i in (0,1)]
    f=json.loads((folder/'first.json').read_bytes())
    x,y=map(F,f['contact']['mean'])
    assert 0<x<=lo<=hi<=y
    print('scalar',old.fmt(lo,False),old.fmt(hi),len(raw),expect)
if __name__=='__main__':calc()
