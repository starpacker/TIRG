"""Lower-rank increment only; do not merge old baselines here."""
from third import *
import returned as old
def run_low():
    data={H:(x,x)for H,x in read_trial().items()}
    rows=old.s.transfer(data,old.grid)
    raw=json.dumps([[H.hex(),a,b]for H,(a,b)in sorted(rows.items())],separators=(',',':')).encode('ascii')
    sha=compressed('returned.json',raw)
    return dict(unit='1e-6',scale=old.grid,sha256=sha,increment=old.summarize(rows))
if __name__=='__main__':receipt('returned',run_low())
