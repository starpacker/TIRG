"""Check the output lift by reversing the last split into every possible ordered source."""
from exact_lift import *
from itertools import combinations

def reverse(H,trial):
    variations=(2,3) if len(H)==6 else (3,)
    y=F()
    for r in variations:
        for sub in set(combinations(H,r)):
            U=bytes(sub)
            j=c.S.total(c.dec(U))
            if j not in c.id0:continue
            marker=c.id0[j]
            B=H
            for i in U:B=B.replace(bytes([i]),b'',1)
            src=B+bytes([marker])
            orbit={bytes(sorted(src.translate(g)))for g in c.trans}
            x=trial[min(orbit)]
            y+=F(x*src.count(marker),len(orbit))*c.S.vertex(j,(),c.dec(U))
    y*=150000*len({bytes(sorted(H.translate(g)))for g in c.trans})
    assert y.denominator==1
    return int(y)

def audit(trial,report):
    chosen={}
    def inspect(blocks):
        for raw in blocks:
            for h,n,v,prior,k,orbit,hit in row.iter_unpack(raw):
                H=h[:n]
                x=int.from_bytes(v,'little',signed=True)
                key=n,H.count(c.Z)
                if key not in chosen or abs(x)>abs(chosen[key][1]):chosen[key]=(H,x)
            yield raw
    with tempfile.TemporaryDirectory(prefix='tirg-lift-check-') as tmp:
        api=compile_lift(Path(tmp))
        try:ans=measure(inspect(run_api(api,trial)),None,report)
        finally:
            api.done()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    for H,x in chosen.values():
        assert x==reverse(H,trial)
    ans['checked_words']={H.hex():x for H,x in sorted(chosen.values())}
    return ans
def run():
    t={bytes.fromhex(h):x for h,x in json.loads(gzip.decompress((pl.here/'joint_control.json.gz').read_bytes()))}
    a=json.loads(json.dumps(audit(t,s.read('density_patch/joint'))))
    b=s.read('density_patch_exact/overlap')
    assert all(a[k]==v for k,v in b.items()if k!='overlap')
    return a
if __name__=='__main__':print(json.dumps(run(),indent=1))
