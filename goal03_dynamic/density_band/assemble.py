"""Disk-bucketed exact construction, with one grid error per nonzero."""
from stencil import *
import tempfile,hashlib
from contextlib import ExitStack
grid=1<<40
step=struct.Struct('<16sqq')
bins=128
def prefix(v):return v.translate(bytes.maketrans(bytes(range(123)),bytes(range(1,124))))
def word(x):return bytes(i-1 for i in x[1:] if i)
def assemble(work,R=133,C=F('1.02'),log=False):
    cols,d=ready(R)
    n=len(cols)
    t=time.monotonic()
    with ExitStack() as methods:
        output=[methods.enter_context((work/f'p{i}').open('wb',buffering=256*1024)) for i in range(bins)]
        cnt=0
        norm2=0
        diag=set()
        low=set()
        beta=F(q[Z],500)
        factors=[F(factorial(k))/beta**k for k in range(80)]
        signs=[(e,j0) for e in (0,1) for j0 in range(4)]
        scale=[{(e,j0):((k if e else 1)*comb(k-e,j0) if k>=e+j0 else 0)
                for e,j0 in signs} for k in range(80)]
        for num,(u,group) in enumerate(d.items()):
            tab=build(u)
            if log and num%25==0:print(num,len(d),cnt,round(time.monotonic()-t,2),file=sys.stderr,flush=True)
            norm_u=normal(u)
            buf=[bytearray() for _ in range(bins)]
            lo={}
            for l,i in group:
                f=F(rate(cols[i]),500)
                lo[l]=(R-f)/(f*f*norm_u*factors[l])
            terms={}
            trans={}
            for (v,h),a in tab.items():
                if v not in trans:trans[v]=(prefix(v),normal(v),rate(v))
                pv,wv,tv=trans[v]
                assert len(v)<=15
                bucket=buf[zlib.crc32(v)%bins]
                sig=(tv,wv,h)
                if sig not in terms:
                    rec=[]
                    for l,i in group:
                        s=l+h
                        if s<0:continue
                        delta=F(tv+s*q[Z],500)-R if s or v else R*(C-1)
                        assert delta
                        y=grid**2*wv*lo[l]*factors[s]/abs(delta)
                        rec.append((l,s,i,1 if delta<0 else -1,y.numerator,y.denominator*B**2,scale[l]))
                    terms[sig]=rec
                for l,s,i,sign,p,q0,sc in terms[sig]:
                    x=sum(sc[e,j0]*c for e,j0,c in a)
                    if not x:continue
                    z=isqrt((x*x*p)//q0)
                    assert z<1<<60
                    if sign==1:low.add(unpack(v,s))
                    if v==u and s==l:diag.add(i)
                    norm2+=z*z
                    cnt+=1
                    # sign of column index records the sign of the row outer product.
                    bucket+=step.pack(bytes([s])+pv,sign*(i+1),z if x>=0 else -z)
            for f,chunk in zip(output,buf):f.write(chunk)
        assert len(diag)==n and low==set(cols)
    obj=dict(R=R,C=str(C),n=n,transverse=len(d),entries=cnt,norm2=norm2,grid=grid,
             low_by_rate=dict(sorted(Counter(rate(u) for u in cols).items())))
    (work/'head.json').write_text(json.dumps(obj),encoding='ascii')
    return obj
if __name__=='__main__':
    import os
    w=Path(tempfile.mkdtemp(prefix='tirg-gram-'))
    print(w,flush=True)
    a=assemble(w,int(sys.argv[1]) if len(sys.argv)>1 else 133,log=True)
    print({k:v for k,v in a.items() if k!='low_by_rate'})
