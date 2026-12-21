"""All low returns from the seventh, second sixth and eighth tests."""
from pathlib import Path
import json,sys,gzip
loc=Path(__file__).resolve().parent
sys.path.insert(0,str(loc.parent/'density_patch'))
import staged_transfer as p
def adjust(where,sources,write):
    trial=where/'controls.json.gz'
    x=None if write else {bytes.fromhex(h):a for h,a in json.loads(gzip.decompress(trial.read_bytes()))}
    rep,rows,X=p.update(*sources,trial=x)
    p.r.compress(trial,X,write)
    p.r.compress(where/'rows.json.gz',rows,write)
    return rep['shared']
def sources():
    for name in ('density_seven_low','density_second','density_eight_low'):
        key='/returned' if name=='density_second' else '/checked'
        assert p.s.read(name+key)['scale']==p.grid==10**28
        yield p.pl.source(loc.parent/name/'returned.json.gz')
if __name__=='__main__':
    print(json.dumps(adjust(loc,list(sources()),'--store'in sys.argv),indent=1))
