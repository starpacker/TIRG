"""Independent ordered kernels, including the derivative at zero momentum."""
from compute import *
from math import lcm
sys.path.insert(0,str(dest.parent/'density_phase_time'))
import transfer as tr
unit=lcm(*(c.q[i]+c.q[j]+c.q[k] for i in range(123)for j in range(123)
          if (k:=c.ix.get(c.w[i]+c.w[j])) is not None))*c.B
def wt(v):return prod(1+((i*i+7*i+45)%13)%3 for i in v)
@cache
def rebuild(i,C,n,reverse):
    k=n+len(C)
    L=tuple(122-y for y in C)
    total=Counter()
    for h,x in c.vertex(i,C,n):
        total[h]+=x*(unit//c.B)
    if reverse and k==2:
        for h,m in c.replacement(c.w[i]+sum(c.w[y]for y in C),n):
            y,z=L+tuple(h)
            def b(a,b):
                return -F('0.412')-F('0.18')*sum(p*q for p,q in zip(c.X[a],c.X[b]))
            M=(c.q[i]*b(y,z)+c.q[y]*b(122-i,z)+c.q[z]*b(122-i,y))/(c.q[i]+c.q[y]+c.q[z])
            d=unit*2*(b(y,z)-M)*m*F(fac(2),fac(n))*prod(F(500,c.q[a]) for a in C)
            assert d.denominator==1
            total[h]-=d.numerator
    return total
@cache
def weights(i,C,n,reverse):
    V=rebuild(i,C,n,reverse)
    return sum(V.values()),sum(wt(u)*x for u,x in V.items())
def direct(k,reverse):
    T=tr.defect(c.X[k],-1 if reverse else 1)
    I={c.enc(H):x for H,x in T.items()if x}
    assert I==raw(k,minus if reverse else plus)
    exact=Counter();mom=Counter()
    for H,x in I.items():
        a=x*unit
        assert a.denominator==1
        for j,i in enumerate(H):
            R=H[:j]+H[j+1:]
            for l in range(len(R)+1):
                for S in combinations(range(len(R)),l):
                    C=bytes(R[s]for s in S)
                    A=c.without(R,S)
                    for n in range(4-l):
                        d=n+len(A)
                        u,v=weights(i,C,n,reverse)
                        mom[0,d]+=u*a.numerator
                        mom[1,d]+=v*a.numerator*wt(A)
                        if d<=3:
                            for h,y in rebuild(i,C,n,reverse).items():exact[bytes(sorted(A+h))]+=a.numerator*y
    return exact,mom
def check(api,idx):
    k=target[idx];H=K[k]
    data=json.loads((dest/'checked.json').read_bytes())[str(H)]
    old=json.loads((dest.parent/'density_tri_force'/f'k{H}.json').read_bytes())
    assert all(x['direct']==y['F']for x,y in zip(data,old['table'],strict=True))
    assert sorted(map(abs,c.X[k]))==sorted(map(abs,old['mode']))
    assert tr.q[c.X[k]]==F(c.q[k],500)
    D0,M0=direct(k,False)
    D1,M1=direct(k,True)
    D2=D0.copy();D2.subtract(D1)
    M2=M0.copy();M2.subtract(M1)
    detail={}
    for tag,E,T in [('reverse',D1,M1),('odd',D2,M2),('direct',D0,M0)]:
        _,fn=bound(idx,tag)
        bins,stats=fn(api,'F',F(),F())
        z=ct.create_string_buffer(512)
        api.signed_totals.argtypes=[ct.c_void_p]
        api.signed_totals.restype=None
        api.signed_totals(z)
        for p in range(2):
            for m in range(8):
                l=32*(8*p+m)
                x,y=[int.from_bytes(z[j:j+16],'little',signed=True)for j in (l,l+16)]
                assert x*unit**2<=T[p,m]*S<=y*unit**2
        var=Counter()
        for U,x in E.items():
            v=F(x*x*c.mul(U)*500**len(U),unit**4*prod(c.q[i]for i in U))
            for i in U:var[len(U),c.w[i]]+=v/len(U)
        delta=[]
        for m in (1,2,3):
            for i in c.w:
                upper=bins[m][1].get(i,F())*fac(m)
                d=upper-var[m,i]
                assert 0<=d<F('2e-8')
                delta.append(d)
        detail[tag]=dict(ranks=sorted(bins),largest_gap=rates.fmtval(max(delta)))
    templates.cache_clear();c.vertex.cache_clear();rebuild.cache_clear();weights.cache_clear()
    print(H,detail,flush=True)
    return detail
if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tirg-odd-audit-')as d0:
        api=compiled(d0,True)
        try:out={str(K[target[i]]):check(api,i)for i in range(3)}
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    if '--store'in sys.argv:
        with (dest/'audit.json').open('x')as f:json.dump(out,f,indent=1);f.write('\n')
    else:assert out==json.loads((dest/'audit.json').read_bytes())
