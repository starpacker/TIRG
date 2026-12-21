"""Deterministic curvature and all remaining constant/low-rank static projections."""
import sys,json,gzip
from pathlib import Path
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_patch'))
import staged_transfer as st
from staged_transfer import F,c,grid
from math import ceil
def inputs(full):
    z=bytes([c.id0[(0,0,0)]])
    a=c.canon(bytes(c.id0[t]for t in ((0,-1,0),(1,2,0),(-1,-1,0))))
    assert a.hex()=='06585d'
    rows={a:(-720000*grid,)*2}
    if full:
        table=st.s.read('static_bridge/cert')
        for name,(lo,hi)in table.items():
            if name=='T0':H=a
            elif name=='constant':H=b''
            elif name=='Y':H=z
            elif name.startswith('pair'):
                i=c.id0[tuple(map(int,name[4:]))]
                H=c.canon(bytes([i,122-i]))
            else:continue
            p,q=rows.get(H,(0,0))
            rows[H]=p+F(lo)*grid*10**6//1,q+ceil(F(hi)*grid*10**6)
        old,_=st.s.selection()
        assert len(rows)==13 and not rows.keys()&old.keys()
    return rows
def run(full,build):
    v=inputs(full)
    fn=place/('combined.gz'if full else 'curvature.gz')
    if build:
        trial=st.Matrix().solve(v)
        with fn.open('xb')as f:
            f.write(gzip.compress(json.dumps([[H.hex(),z]for H,z in sorted(trial.items())],separators=(',',':')).encode(),mtime=0))
    trial={bytes.fromhex(h):x for h,x in json.loads(gzip.decompress(fn.read_bytes()))}
    stats,inc,_=st.update(v,trial=trial)
    m=stats['shared']
    x={i:m[i]for i in ('inputs','increment_center','increment_residual','raising')}
    x['negative']=stats['standalone']['negative']
    return x
if __name__=='__main__':
    print(json.dumps({label:run(i,'--build'in sys.argv)for i,label in enumerate(('curvature','combined'))},indent=1))
