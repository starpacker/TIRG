"""Cross-check all high-frequency atoms using first-order states and direct vertices."""
from roots import load_terms,install,s,qk,c,F,Counter,cache,json,sys
from rank import src
from math import factorial

@cache
def vector(x,r):
    # Verify the replacement table and determine atom prices independently
    # from the pointwise dot-product formula of the ordered vertex.
    v={}
    enc={}
    for U in s.fresh(x,r):
        p=factorial(r)//s.mult(U)
        assert p*s.mult(U)==factorial(r)
        t=s.rate(U)
        k=s.vertex(x,(),U)/p
        assert v.setdefault(t,k)==k
        enc[qk.enc(U)]=p
    assert enc==dict(qk.replacement(qk.code(x),r))
    return list(v.items())

def lift(B):
    x=s.neg(qk.mom(B))
    assert x in qk.id0
    return qk.canon(B+bytes([qk.id0[x]]))

def run():
    install()
    acc=Counter()
    waves=src.inputs()
    for (E,M),states in waves.items():
        for S,group in states.items():
            n=len(S)+len(E)+len(M)-1
            if n<4:continue
            for x,m in Counter(S).items():
                A=s.remove(S,(x,))
                B=qk.canon(qk.enc(A+M+E))
                assert n==len(B) and s.neg(s.total(A+M+E))==x
                base=s.rate(A)
                for r in range(7-n,4):
                    assert r in (2,3)
                    for t,k in vector(x,r):
                        z=base+t
                        for early,R,T,w in group:
                            v=w*(m*k)
                            if early is None:pay=v
                            elif early:pay=s.fil((z+s.rate(M),),T+(z,))*v
                            else:pay=s.fil(R+(z,),T)*v
                            acc[n+r,B,int(500*t)]+=pay
        print('waves',len(E),len(M),'atoms',len(acc),file=sys.stderr,flush=True)
    out={}
    for N in (7,8):
        table=load_terms(N)
        widths=0
        by={}
        for B,t,l,h in table:
            y=acc.pop((N,B,t))
            assert y.a<=h and l<=y.b
            widths=max(widths,y.b-y.a)
            by.setdefault(len(B),set()).add(B)
        out[N]=dict(verified_atoms=len(table),max_width=widths,
               counts_by_survivors={n:len(b) for n,b in by.items()},
               potential_columns={n+1:len(set(lift(B) for B in b)) for n,b in by.items()})
        if N==7:shared=by[5]
        else:assert shared==by[5]
    assert not acc
    # Audit suffix weights for every orientation as well.
    for x in s.order:
        for r in (2,3):vector(x,r)
    return dict(layers=out,shared_survivors=len(shared),exact_vertex_checks=vector.cache_info().currsize,
                grid=c.SCALE)
if __name__=='__main__':print(json.dumps(run(),indent=1))
