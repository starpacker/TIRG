"""Overlap the equal-time and history endpoint residual with selected high ranks."""
from intersect import *
from math import isqrt
from collections import Counter
def match(work,diag):
    api=api_start(work,18)
    row=struct.Struct('<16s16sH')
    try:
        bins=Counter()
        radius=Counter()
        counts=Counter()
        for j in range(128):
            z=np.fromfile(diag/f'd{j}',dtype=np.dtype('V16,V16,<u2'))
            u=z[(z['f2']==9)|(z['f2']==10)]
            code=u['f0'].tobytes()
            out=ct.create_string_buffer(2*len(code))
            rc=api.evaluate(code,len(code)//16,out)
            assert rc==0,(j,rc)
            for (key,raw,t),(word,r,m,o,n) in zip(row.iter_unpack(u.tobytes()),struct.iter_unpack('<16s4i',out.raw),strict=True):
                assert t==n
                counts[n]+=1
                q=int.from_bytes(word,'little',signed=True)*int.from_bytes(raw,'little',signed=True)
                if not q:continue
                d=prod(c.q[i-1] for i in key[1:]if i)*1487**key[0]
                x=isqrt(q*q*m*o*500**n//d)
                bins[r]+=x if q>=0 else -x
                radius[r]+=1
            if j%32==0:print(j,counts,file=sys.stderr,flush=True)
        assert counts=={9:252011,10:643502}
        return dict(terms=counts,unit=72000*10**36,mixed=[[r,bins[r],radius[r]]for r in sorted(bins)])
    finally:close(api)
if __name__=='__main__':print(json.dumps(match(*map(Path,sys.argv[1:3])),indent=1))
