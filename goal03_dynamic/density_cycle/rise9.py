"""Seven into nine after both seventh-rank corrections."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_budget'))
from tail import *
def chunks7(work,n):
    assert n==7
    read=lambda name:(work/name).read_bytes()
    raw=read('source7')
    assert hashlib.sha256(raw).hexdigest()==b.read('density_middle/sources')[1]['sha256']
    old={h:b.val(z)for h,z in struct.iter_unpack('<7sx16s',raw)}
    hashes=[hashlib.sha256()for _ in range(3)]
    with (work/'out7').open('rb')as f,(work/'ans7_7').open('rb')as u,(work/'ans7b').open('rb')as v:
        while block:=f.read(16384*40):
            a=u.read(len(block));d=v.read(len(block))
            for h,x in zip(hashes,(block,a,d)):h.update(x)
            H=np.frombuffer(block,np.uint8).reshape(-1,40)[:,:7].copy()
            rates=(4500*b.K[H]+1487).sum(axis=1).tolist()
            z=[b.val(x)+b.val(y)for (x,),(y,)in zip(struct.iter_unpack('<16s24x',a),struct.iter_unpack('<16s24x',d),strict=True)]
            A=[abs(old.pop(block[40*i:40*i+7],0)+500*t//r)+3 for i,(r,t)in enumerate(zip(rates,z))]
            yield H,A
        assert not u.read(1)and not v.read(1)and not old
    for h,p in zip(hashes,('density_seven','density_pair7','density_cycle')):
        assert h.hexdigest()==b.read(p+'/checked')['sha256']
def seven(w):
    b.chunks=chunks7
    with tempfile.TemporaryDirectory(prefix='tirg-s7x-')as t:
        lib=b.init2(Path(t))
        try:return b.charge(*b.collect2(lib,w,7),7,3)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
if __name__=='__main__':
    with contextlib.redirect_stdout(sys.stderr):ans=seven(Path(sys.argv[1]))
    print(json.dumps(ans,indent=1))
