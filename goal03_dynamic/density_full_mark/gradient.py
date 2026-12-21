"""Mark which derivative was applied at the terminal cut, including early contractions."""
from norm import *
from fractions import Fraction as F
from struct import pack
def extras():
    sys.path.insert(0,str(base.parent/'density_overlap'))
    # Run selection with its own module search order.
    import subprocess
    code="""import sys,json
sys.path.insert(0,sys.argv[1])
import source as z
d=z.selection()[0]
print(json.dumps([[h.hex(),str(a),str(b)] for h,(a,b)in d.items()if len(h)>=6]))"""
    z=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8','-c',code,str(base.parent/'density_overlap')]))
    assert len(z)==76
    for k,a,b in z:
        h=bytes.fromhex(k)
        yield h.ljust(8,b'\xff')+pack('<d',float((F(a)+F(b))*250*10**6/c.rate(h)))
def run(work,dest):
    saved=g.folder8;g.folder8=base
    src=Path(tempfile.gettempdir())/'tirg-pre-d3'
    with tempfile.TemporaryDirectory(prefix='tirg-open-')as tmp:
        try:api=g.library(Path(tmp),'gradient')
        finally:g.folder8=saved
        try:
            p=ct.c_void_p;i=ct.c_int
            api.apply.argtypes=[p,i,p,i]
            api.base.argtypes=[p,p,i]
            api.summary.argtypes=[p,p,ct.c_char_p]
            assert not api.begin()
            hs={}
            for word in ['a','d','da','dc','dd','ac','dac','ddc']:
                E=bytes(c.id0[letters[x]]for x in word)
                buf=(src/(word+'.bin')).read_bytes()
                hs[word]=hashlib.sha256(buf).hexdigest()
                assert hs[word]==json.loads((src/(word+'.done.json')).read_bytes())['sha256']
                n=api.apply(buf,len(buf)//16,E,len(E))
                print(word,n,flush=True,file=sys.stderr)
                assert n>=0,n
            other=b''.join(extras())
            files=(ct.c_char_p*3)(*(str(work/f'source{n}').encode()for n in (6,7,8)))
            for n,t in enumerate(json.loads((base.parent/'density_middle/sources.json').read_bytes())):
                assert g.digest(Path(files[n].decode()))==t['sha256']
            rc=api.base(files,other,76)
            assert rc==0,rc
            out=np.zeros((9,10));stats=np.zeros(9,dtype=np.uint64)
            rc=api.summary(out.ctypes.data,stats.ctypes.data,str(dest).encode())
            assert not rc,rc
            assert dest.stat().st_size==88*int(stats.sum())
            assert np.allclose(out[:,5],out[:,8]+out[:,9],rtol=1e-8)
            return dict(sources=hs,sha256=g.digest(dest),orders=stats.tolist(),terms=out.tolist())
        finally:close(api)
if __name__=='__main__':print(json.dumps(run(*map(Path,sys.argv[1:3])),indent=1))
