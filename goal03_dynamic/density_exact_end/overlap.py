"""Lift the signed high-rank kernel to arbitrary derivative slots, without rank selection."""
from eight import *
from math import comb
from contextlib import contextmanager
import hashlib
old=here8.parent/'density_signed'
def expand():
    # The marked slot is part of the orbit. For an equal-momentum class,
    # group its equal records only after verifying exact equality.
    kernel=(old/'gram.c').read_text('utf8')
    assert kernel.count('double scale){')==1
    kernel=kernel.replace('double scale){','double scale,const double*modes){')
    kernel=kernel.replace('scale*(l-k)/variance[x]','scale*(l-k)/variance[x]*modes[x]')
    left=kernel.index('static int collect(')
    right=kernel.index('static int radix(')
    kernel=kernel[:left]+(here8/'collect.h').read_text('utf8')+kernel[right:]
    fold=(old/'fold.c').read_text('utf8')
    return fold.replace('#include "gram.c"',kernel)
@contextmanager
def compiled():
    with tempfile.TemporaryDirectory(prefix='tirg-gram-leg-')as w:
        here=Path(w)
        transform=expand().replace('#include "../density_oct/basis.c"','#include "'+(here8.parent/'density_oct/basis.c').as_posix()+'"')
        (here/'held.c').write_bytes(transform.encode())
        saved=g.folder8
        try:
            g.folder8=here
            api=g.library(here,'held')
        finally:g.folder8=saved
        api.streamed.argtypes=[ct.c_char_p,ct.c_int]*2+[ct.c_int]*2+[ct.c_void_p]*3
        try:yield api
        finally:close(api)
def cost(api,src,n7,n8,f):
    cap=comb(7,f)*(7-f)*n7+(comb(8,f)*(8-f)*n8 if f>3 else 0)
    ns=2**min(8,max(0,(cap//5100000).bit_length()))
    print('face',f,'parts',ns,'cap',cap,file=sys.stderr,flush=True)
    z=np.zeros((ns,2,4,4))
    cts=np.zeros((ns,18),dtype='<u8')
    with tempfile.TemporaryDirectory(prefix='tirg-fold-high-')as tmp:
        names=(ct.c_char_p*ns)(*(os.fsencode(Path(tmp)/str(k))for k in range(ns)))
        rc=api.streamed(os.fsencode(src),n7,os.fsencode(src),n8,f,ns,names,z.ctypes.data,cts.ctypes.data)
        assert not rc,(f,rc)
    assert np.isfinite(z).all() and int(cts[:,17].sum())<=cap
    print('signed',f,z[:,0].sum(axis=(0,2)),file=sys.stderr,flush=True)
    return dict(m=n7,n=n8,f=f,entries=cts.tolist(),values=z.tolist())
def run(src,indices,directory):
    model=json.loads((base/'gradient.json').read_bytes())
    assert model['sha256']==g.digest(src)
    with compiled()as api:
        for f in indices:
            d=directory/f'face{f}.json'
            assert not d.exists()
            table=cost(api,src,*model['orders'][7:],f)
            with d.open('x',encoding='ascii')as out:json.dump(table,out,separators=(',',':'));out.write('\n')
if __name__=='__main__':
    run(Path(sys.argv[1]),list(map(int,sys.argv[3:])) or range(3,8),Path(sys.argv[2]))
