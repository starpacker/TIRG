"""Pair the 8,417,833-row endpoint residual with g, R and signed low columns."""
from pathlib import Path
import sys
here3=Path(__file__).resolve().parent
sys.path.insert(0,str(here3.parent/'density_adjoint4'))
from certificate import *
from collections import Counter
from functools import cache
W=10**22
@cache
def factor(freq):
    lam=F(freq,500)
    v=abs(lam-144)*10**8/metric(lam)**2
    return v.numerator,v.denominator,1 if lam>144 else -1
def run(diag,space):
    meta=read('density_high/checked')['source']
    old=read('density_reprice/cross')
    h,g,l,a,w=low()
    vals,_=small(h,l,a,w)
    # Exact R and g amplitudes on the unit-norm basis, rounded to 10^-22.
    def amp(t,b):
        y=isqrt((t*t*W*W/b)//1)
        return y if t>0 else -y
    smalls={encoded(H).ljust(16,b'\0'):(amp(v,t),amp(u,t)) for H,v,u,t in zip(h,a,l,w)if H}
    assert len(smalls)==11592
    dot=[0]*7959
    pos=neg=nn=norm=0
    counts=Counter();sq=Counter();cr=Counter();dev=Counter()
    ga=err=0
    with native(here3/'inner.c')as api:
        setup(api,h,g,vals)
        api.batch_inner.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p]
        for j in range(128):
            tmp={}
            z=(diag/f'd{j}').read_bytes()
            buf=ct.create_string_buffer(len(z)//34*16)
            rc=api.batch_inner(z,len(z)//34,buf)
            assert rc==0,rc
            for (key,y,n),(r,o,m) in zip(struct.iter_unpack('<16s16sH',z),struct.iter_unpack('<qii',buf.raw),strict=True):
                v=int.from_bytes(y,'little',signed=True)
                legs=[c.q[i-1]for i in key[1:]if i]+[1487]*key[0]
                rate=sum(legs)
                assert len(legs)==n and key not in tmp
                counts[rate]+=1
                sq[rate]+=v*v
                x,d,sg=factor(rate)
                val=isqrt(v*v*x//d)
                tmp[key]=(val if v*sg>0 else -val,sg)
                if n<=5:
                    a0,b0=smalls.pop(key)
                    ga+=a0*v
                    err+=abs(v)
                    cr[rate]+=v*b0
                    dev[rate]+=abs(v)
                elif n<=8 and o:
                    u=prod(legs)*m
                    t=o*500**n*10**20
                    assert r or m
                    a1=isqrt(t*r*r//u)
                    e1=isqrt(t*200**2//u)+2
                    cr[rate]+=v*(a1 if r>=0 else -a1)
                    dev[rate]+=abs(v)*e1
            for key,col,v in struct.iter_unpack('<16sqq',(space/f'p{j}').read_bytes()):
                nn+=1
                norm+=v*v
                if key in tmp:
                    y,sg=tmp[key]
                    assert sg*col<0
                    dot[abs(col)-1]+=v*y
                    if sg>0:pos+=1
                    else:neg+=1
            if not j%32:print('done',j,pos,neg,len(smalls),file=sys.stderr,flush=True)
    assert not smalls and nn==meta['entries'] and norm==meta['norm2']
    assert old['positive_hits']==pos and old['negative_hits']==neg
    hist=[[r,counts[r],sq[r]]for r in sorted(counts)]
    assert hist==old['histogram']
    return dict(unit=W*10**18,alpha=str(alpha),center=[ga,err],
        cross=[[r,cr[r],dev[r]]for r in sorted(cr)],dot=dot)
if __name__=='__main__':print(json.dumps(run(*map(Path,sys.argv[1:3])),separators=(',',':')))
