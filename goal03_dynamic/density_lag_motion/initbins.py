"""Reuse interval force bins. No new physical data."""
from pathlib import Path
import sys,os,gzip,json,tempfile
folder=Path(__file__).resolve().parent
sys.path[:0]=[str(folder.parent/f'density_phase_{tag}')for tag in ('force','reverse')]
import rates as rr
import paired as old
from fractions import Fraction as F
def allbins(s,e):
    with tempfile.TemporaryDirectory(prefix='tirg-flux-')as tmp:
        api=rr.compile_at(tmp)
        try:
            for col in ['F','G']:
                B,stats=rr.collect(api,col,F(s),F(e))
                yield col,B,stats
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def pack(A):
    return {str(i):[{str(a):str(t)for a,t in g.items()}for g in v]for i,v in A.items()}
def unpack(A):
    return {int(i):[{int(a):F(t)for a,t in g.items()}for g in v]for i,v in A.items()}
def generate(s,e,ref):
    out={}
    for col,B,st in allbins(s,e):
        assert st==ref[col]['stats']
        assert rr.fmtval(sum(rr.fac(i)*b[0][0]for i,b in B.items()))==ref[col]['gamma2']
        out[col]=pack(B)
    return out
if __name__=='__main__':
    table=old.load('density_phase_force/checked.json')
    f=folder/'bins.gz'
    d=generate(0,1,table['full'])
    print({k:len(str(v))for k,v in d.items()})
    if '--write'in sys.argv:
        with f.open('xb')as fp:fp.write(gzip.compress(json.dumps(d).encode(),mtime=0))
    else:assert d==json.loads(gzip.decompress(f.read_bytes()))
