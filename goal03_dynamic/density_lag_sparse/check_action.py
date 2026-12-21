"""Diagnostic re-evaluation of the normalized rows against exact input words."""
from coherent import *
def run(dest):
    ref=json.loads((dest/'coherent.json').read_bytes())
    assert list(map(list,masks))==ref['sign_masks']
    result=[]
    with native()as a:
        p=ct.c_void_p
        a.walk.argtypes=[ct.c_int,p,ct.c_int,p,p]
        for n in range(3,11):
            t=np.memmap(dest/f'rank{n}.bin',mode='r',dtype=dtype)
            v=(ct.c_double*5)()
            rc=a.walk(n,t.ctypes.data,len(t),bytes(bits),v)
            assert not rc,rc
            exact=[x/ref['denominator']for x in ref['numerators'][n]]
            gap=max(abs(x-y)for x,y in zip(exact,v[:3],strict=True))
            assert gap<v[3]+2e-8*v[4] and len(t)<1<<26
            result.append(dict(degree=n,rows=len(t),max_gap=gap,rounding_sum=v[3],mass=v[4]))
    return result
if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=1))
