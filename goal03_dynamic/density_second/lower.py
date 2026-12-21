"""Additional low-order source associated with the second sixth-order trial."""
from refine import *
import returned as old
def evaluate2():
    rows=old.s.transfer({k:(x,x) for k,x in recover().items()},old.grid)
    out=[[H.hex(),x,y]for H,(x,y)in sorted(rows.items())]
    path=stage/'returned.json.gz'
    if '--store' in sys.argv:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
    else:assert json.loads(gzip.decompress(path.read_bytes()))==out
    return dict(unit='1e-6',scale=old.grid,increment=old.summarize(rows))
if __name__=='__main__':print(json.dumps(evaluate2(),indent=1))
