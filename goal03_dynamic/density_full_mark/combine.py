"""Collapse all contemporaneous terms BEFORE applying the last generator."""
from norm import *
def run(bits,words,cycle=None):
    src=Path(tempfile.gettempdir())/'tirg-pre-d3'
    with tempfile.TemporaryDirectory(prefix='tirg-collapsed-')as w:
        old=g.folder8;g.folder8=base
        try:api=g.library(Path(w),'correlate'if cycle else 'combine')
        finally:g.folder8=old
        try:
            p=ct.c_void_p;i=ct.c_int
            api.apply.argtypes=[p,i,p,i];api.summarize.argtypes=[p,p]
            assert not api.begin(bits)
            sizes={}
            for word in words:
                E=bytes(c.id0[letters[x]]for x in word)
                buf=(src/(word+'.bin')).read_bytes()
                assert hashlib.sha256(buf).hexdigest()==json.loads((src/(word+'.done.json')).read_bytes())['sha256']
                n=api.apply(buf,len(buf)//16,E,len(E))
                assert n>=0,n
                print(word,n,flush=True,file=sys.stderr)
                sizes[word]=n
            moment={}
            if cycle:
                api.moment.argtypes=[ct.c_char_p,i,i,p]
                for label in ('source6','source7','source8','signed7','signed8'):
                    raw=np.zeros(6)
                    assert not api.moment(str(cycle/label).encode(),int(label[-1]),int(label.startswith('signed')),raw.ctypes.data)
                    moment[label]=raw.tolist()
            z=np.zeros((3,9));stats=np.zeros(9,dtype=np.uint64)
            rc=api.summarize(z.ctypes.data,stats.ctypes.data)
            assert rc==n==stats.sum()
            return dict(**({"moment":moment} if cycle else {}),sizes=sizes,rows=stats.tolist(),gaussian=z[0,0],norm=np.sqrt(z[:,1:]).tolist(),
                         total=np.sqrt(z[:,1:].sum(axis=1)).tolist())
        finally:close(api)
if __name__=='__main__':print(json.dumps(run(23,['a','d','da','dc','dd','ac','dac','ddc'],Path(sys.argv[1])if len(sys.argv)>1 else None),indent=1))
