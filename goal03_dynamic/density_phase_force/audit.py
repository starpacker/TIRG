"""Checks at s=0 using the original integer vertex before any grouped rate factors."""
from rates import *
def direct(tag):
    # c.vertex archives the exact Wick derivative normalized to denominator c.B.
    # Work on all ranks <=3 with the previous independent normal-ordering routine.
    atoms=Counter()
    signed=Counter()
    def wt(h):
        return prod(1+((t*t+7*t+45)%13)%3 for t in h)
    @cache
    def weighted(i,C,r):
        rows=c.vertex(i,C,r)
        return sum(z for _,z in rows),sum(wt(h)*z for h,z in rows)
    for H,v in inp(tag).items():
        x=v*c.B
        assert x.denominator==1
        for i,j in Counter(H).items():
            R=H.replace(bytes([i]),b'',1)
            for l in range(4):
                for I in combinations(range(len(R)),l):
                    A=c.without(R,I)
                    C=bytes(R[z]for z in I)
                    for r in range(4-l):
                        rank=len(A)+r
                        y,t=weighted(i,C,r)
                        signed[0,rank]+=x.numerator*j*y
                        signed[1,rank]+=x.numerator*j*t*wt(A)
                        if rank<=3:
                            for T,z in c.vertex(i,C,r):
                                atoms[bytes(sorted(A+T))]+=x.numerator*j*z
    return atoms,signed
def point(api,tag):
    ref,tgt=direct(tag)
    D,stats=collect(api,tag,F(),F())
    raw=ct.create_string_buffer(2*8*2*16)
    api.signed_totals.argtypes=[ct.c_void_p]
    api.signed_totals.restype=None
    api.signed_totals(raw)
    for k in range(2):
        for rank in range(8):
            i=32*(8*k+rank)
            a,b=[int.from_bytes(raw[p:p+16],'little',signed=True)for p in (i,i+16)]
            assert a*c.B*c.B<=S*tgt[k,rank]<=b*c.B*c.B
    c.vertex.cache_clear()
    M=Counter()
    rates=Counter()
    for H,num in ref.items():
        if not num:continue
        assert 1<=len(H)<=3
        z=F(num*num*c.mul(H)*500**len(H),c.B**4*prod(c.q[j]for j in H))
        M[len(H)]+=z
        for i in H:rates[len(H),c.w[i]]+=z/F(len(H))
    for d in (1,2,3):
        r=M[d]
        up=D[d][0][0]*fac(d)
        print(tag,d,float(r),float(up-r),flush=True)
        assert 0<=up-r<F('2e-8')
        for v in range(123):
            p=c.w[v]
            e=rates[d,p]
            z=D[d][1].get(p,0)*fac(d)
            assert 0<=z-e<F('2e-8')
    # In one direction all slots are identical and each upper graph contraction
    # is an equality. Check the same 0..7 rank transfer against Hermite multiplication.
    coeff=Counter()
    for i,j in product(range(1,8),repeat=2):
        for l in range(min(i,j)+1):
            w=comb(i,l)*comb(j,l)*fac(l)
            coeff[i+j-2*l]+=F(w,2**(i+j))
    # Table entries are squared norms, choose exact powers 4^{-n}.
    D={n:[{0:F(1,4**n)}for _ in range(n+1)]for n in range(1,8)}
    diag=sum(fac(n)*x*x for n,x in coeff.items())
    assert 0<=graph(D)-diag<F('2e-8')
    # Test the Fock commutator on a circular chaos by numerical matrix assembly.
    sys.path.insert(0,str(here.parent/'density_force_p'))
    import fockbound
    z={n:[{0:F(1,4**n)}for _ in range(n+1)]for n in range(1,6)}
    e=[0]+[fac(n)/4**n for n in z]
    y=fockbound.bounds(e,limit=8)[8]**8
    assert abs(y/float(rbound(z))-1)<1e-12
if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tirg-audit-')as d:
        api=compile_at(d,True)
        try:
            for tag in ['F','G']:point(api,tag)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
