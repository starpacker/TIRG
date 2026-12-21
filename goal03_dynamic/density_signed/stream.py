"""Store every shard sum and add only the final 14 scalar entries as fractions."""
from pilot import *
def run_shards(w,a,b,level,f,api):
    p=ct.c_void_p
    api.streamed.argtypes=[p,ct.c_int,p,ct.c_int,ct.c_int,ct.c_int,p,p,p]
    m,n=len(a)//16,len(b)//16
    cap=(comb(7,f)*(7-f)*m if f<7 else 0)+(comb(8,f)*(8-f)*n if f>3 else 0)
    ns=2**min(8,max(0,(cap//11500000).bit_length()))
    print('f',f,'shards',ns,'cap',cap,file=sys.stderr,flush=True)
    z=np.zeros((ns,2,4,4))
    cts=np.zeros((ns,18),dtype='<u8')
    with tempfile.TemporaryDirectory(prefix='tirg-fold-',dir=w)as tmp:
        names=(ct.c_char_p*ns)(*(os.fsencode(Path(tmp)/str(k))for k in range(ns)))
        rc=api.streamed(a,m,b,n,f,ns,names,z.ctypes.data,cts.ctypes.data)
        assert not rc,(f,rc)
    assert np.isfinite(z).all() and int(cts[:,17].sum())<=cap
    return dict(m=m,n=n,f=f,level=level,entries=cts.tolist(),values=z.tolist())
def main(w,level,start):
    api=loadlocal(w,'fold')
    try:
        a,b=(filtered(w,n,level)for n in (7,8))
        for f in range(start,8):
            v=run_shards(w,a,b,level,f,api)
            with (w/f'shard{level}_{f}.json').open('x',encoding='ascii')as g:
                json.dump(v,g,separators=(',',':'))
            print('held',f,'entries',sum(x[-1]for x in v['entries']),np.array(v['values'])[:,0].sum(axis=(0,2)),file=sys.stderr,flush=True)
    finally:close(api)
if __name__=='__main__':main(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
