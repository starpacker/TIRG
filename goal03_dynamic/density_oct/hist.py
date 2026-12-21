"""Rational octet norm with frequency and zero-slot subtotals."""
from force import *
def histogram(work,name):
    api=library(work,'hist')
    api.price.argtypes=[ct.c_char_p]*2+[ct.c_void_p]*2
    buf=ct.create_string_buffer(48*65536)
    peaks=(ct.c_uint64*2)()
    try:n=api.price(*paths(work,'b8',name),buf,peaks)
    finally:close(api)
    assert 0<n<65536,n
    grid=10**46
    A,B,C,D,E=Counter(),Counter(),Counter(),Counter(),Counter()
    for tag,num,value in struct.iter_unpack('<QQ32s',buf.raw[:n*48]):
        count=[(tag>>(4*i))&15 for i in range(10)]
        rate=[1487+4500*i for i,b in enumerate(count) for _ in range(b)]
        assert len(rate)==8 and not count[7]
        j=count[0]
        x=int.from_bytes(value,'little')*grid*500**8
        den=prod(rate)*48*S*S
        q=sum(rate)
        A[j]+=(x+den-1)//den
        b=(x*500+den*q-1)//(den*q)
        B[j]+=b
        C[j]+=num
        D[q//25000]+=b
        E[sum(rate)<72000]+=b
    assert sum(C.values())==31142228
    def sizes(tab):return {k:root(F(tab[k],grid)) for k in sorted(tab)}
    return dict(unit='1e-6',sha256=digest(work/name),max_rad=peaks[0],nonzero=peaks[1],
        total=sum(C.values()),tags=n,rms=root(F(sum(A.values()),grid)),
        negative=root(F(sum(B.values()),grid)),by_zero=sizes(B),counts=dict(sorted(C.items())),
        by_rate_step50=sizes(D),below144=root(F(E[True],grid)))
if __name__=='__main__':print(json.dumps(histogram(Path(sys.argv[1]),sys.argv[2]),indent=1))
