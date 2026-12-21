"""Forward sum, explicitly tagging the second force's future camera contractions."""
from reverse import *
from functools import lru_cache
@lru_cache(50000)
def routes(A,E,M):
    # Future exposures are labelled and none are opposite. Distinguish
    # contraction against an old survivor from contraction against a new leg.
    slots=M+E
    out=[]
    def follow(i,old,keep,must,dq,weight):
        if i==len(slots):
            base=tuple(sorted(old+keep))
            if len(base)<=3:
                out.append((base,tuple(sorted(must)),dq,weight))
            return
        x=slots[i]
        qx=q[x] if i<len(M) else F()
        follow(i+1,old,keep+(x,),must,dq+qx,weight)
        if len(must)<3:
            follow(i+1,old,keep,must+(neg(x),),dq-qx,weight/q[x])
        if neg(x) in old:
            f=old.count(neg(x))
            follow(i+1,remove(old,(neg(x),)),keep,must,dq-qx,weight*f/q[x])
    follow(0,A,(),(),F(),F(1))
    return out

@cache
def unordered_free(B):
    return fresh(neg(total(B)),3-len(B))
@cache
def orbit_label(T):return canon(T)
@cache
def exactmult(A):return mult(A)
@lru_cache(50000)
def resolved(x,C,J,U):
    full=tuple(sorted(J+U))
    # U remains free. The labelled fresh matches multiply by mult(full)/mult(U).
    return c.exactvertex(x,C,full)*exactmult(full)/exactmult(U)
def project(S,E=(),M=()):
    result=Counter()
    for x,f in Counter(S).items():
        old=remove(S,(x,))
        choose=Counter((A,C) for A,C in splits(old,3))
        for (A,C),n in choose.items():
            if len(A)>3+len(E)+len(M):continue
            for B,J,dq,p in routes(A,E,M):
                if len(C)+len(J)>len(B):continue
                for U in unordered_free(B):
                    T=tuple(sorted(B+U))
                    if T==(zero,)*3:continue
                    v=resolved(x,C,J,U)
                    if not v:continue
                    r=c.exactrate(A)+c.exactrate(J)+c.exactrate(U)
                    result[orbit_label(T),r,r+dq]+=f*n*p*v
    return result
def calc():
    install()
    a=Counter()
    stat=Counter()
    raw=Counter()
    W=groups()[0]
    H=tuple(sorted(legs))
    initial=sum(s.fil(R,T)*v for (R,T),v in base(W).items())*F(1,rate(H))
    for X,v in first(H).items():
        if X:stat[X]+=initial*v
    for pattern,w in W.items():
        E,M,T=s.words(pattern)
        U=tuple(sorted(M+T))
        q1,q2=rate(U),rate(T)
        def settle(R,z):
            for X,p in insert(R,E).items():
                if X:stat[X]+=z*p
        for X,v in first(U).items():
            r=rate(X)
            settle(X,s.fil((q1,r),(q2,))*(w*v))
            for (label,p,_),y in project(X,E).items():
                raw[label,(q1,r,p),(q2,)]+=w*v*y
        for X,v in first(T).items():
            r=rate(X)
            for (label,p,t),y in project(X,E,M).items():
                raw[label,(t,),(q2,r,p)]+=w*v*y
            for Y,z in insert(X,M).items():
                l=rate(Y)
                settle(Y,s.fil((l,),(q2,r))*(w*v*z))
                for (label,p,_),y in project(Y,E).items():
                    raw[label,(l,p),(q2,r)]+=w*v*z*y
    for X,v in stat.items():
        for (label,_,_),y in project(X).items():
            a[label]+=v*(y/rate(X))
    for (label,R,T),v in raw.items():
        a[label]+=s.fil(R,T)*v
    return a
def check():
    a=calc()
    ref=json.loads((home/'cubic.json').read_bytes())
    full={tuple(tuple(k) for k in T):(F(l),F(r)) for name,T,l,r in ref['rows']}
    assert set(a)<=set(full)
    for T,(l,r) in full.items():
        if T not in a:assert l==r==0
        else:
            z=a[T]
            assert l<=F(z.a,c.SCALE)<=F(z.b,c.SCALE)<=r
    return dict(all_orbits=len(full),forward_nonempty=len(a),
          nonzero=sum(z.a*z.b>0 for z in a.values()),all_enclosed=True)
if __name__=='__main__':print(json.dumps(check(),indent=1))
