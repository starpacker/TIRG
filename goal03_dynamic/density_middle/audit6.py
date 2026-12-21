"""Compare the native sums against ordered drift contractions on original tag words."""
from run6 import *
from itertools import combinations
def direct(H):
    n=len(H)
    assert 6<=n<=8
    result=Counter()
    for i,x in enumerate(H):
        rest=H[:i]+H[i+1:]
        for b in range(4):
            k=6-n+1+b
            if not 0<=k<=3-b:continue
            for idx in combinations(range(n-1),b):
                C=bytes(rest[j]for j in idx)
                U=bytes(rest[j]for j in range(n-1)if j not in idx)
                for h,v in c.vertex(x,C,k):
                    if v:result[c.canon(U+h)]+=v
    return result
def verify(api):
    init(api)
    # Include repeated roots, zero slots and comparisons with exact opposite pairs.
    tags=[((0,0,0),)*6,((1,0,0),(-1,0,0))*3,((3,0,0),(-3,0,0),(1,0,0),(-1,0,0),(0,0,0),(0,0,0)),
          ((1,2,0),(-1,-1,0),(0,-1,0),(-1,2,1),(1,-1,-1),(0,-1,0))]
    for i in [0,4,10,41,43,70,101,119]:
        tags.append(tuple(c.X[k]for j in (i,(37+2*i)%123,(11+i*7)%123)for k in (j,122-j)))
    sizes={}
    for n in range(6,9):
        cases=[]
        for i,T in enumerate(tags):
            h=T+((0,0,0),)*(n-6)
            if n==7 and i%2:
                h=T[:-1]+(T[-1],(0,0,0))
            if n==8 and i%2:
                h=T+((1,1,1),(-1,-1,-1))
            cases.append(c.canon(c.enc(list(h))))
        if n==7:cases.append(c.canon(c.enc([(1,0,0),(0,1,0),(-1,-1,0),(1,2,2),(-1,-2,-2),(-3,0,0),(3,0,0)])))
        assert all(c.mom(h)==c.zero for h in cases)
        total=0
        for i,H in enumerate(cases):
            z=(-1)**i*((1<<(72+i%5))+1009*i+9)
            out=emit(api,record.pack(H,z.to_bytes(16,'little',signed=True)),n)
            expected=direct(H)
            for key in set(out)|set(expected):
                x,e,_=out.get(key,(0,0,0))
                for v in (z,z+2):
                    assert abs(v*expected[key]-x*c.B)<=e*c.B,(n,key,x,e)
            total+=len(out)
        sizes[n]=dict(inputs=len(cases),output_coefficients=total)
    api.release6()
    return sizes
def main():
    with tempfile.TemporaryDirectory(prefix='tirg-m6-check-')as d:
        api=compile_at(Path(d))
        try:return verify(api)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
if __name__=='__main__':print(json.dumps(main(),indent=1))
