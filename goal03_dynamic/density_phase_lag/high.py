"""144-band signed source and exact lower-matrix product for the integrated trial."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_phase_current'))
import grids
from grids import gzip,json
def compute(dest,space):
    q=grids.run(dest,space,19000)
    path=here/'grids.json.gz'
    if '--write'in sys.argv:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(q,separators=(',',':')).encode(),mtime=0))
    else:
        ref=json.loads(gzip.decompress(path.read_bytes()))
        for field in ('rhs','grid','x_sha256','stats'):assert ref[field]==q[field]
        assert grids.s.exact_mv(space,[ref['inverse']])[0]==ref['product']
    print({m:t['rows']for m,t in q['stats'].items()})
if __name__=='__main__':compute(*map(Path,sys.argv[1:3]))
