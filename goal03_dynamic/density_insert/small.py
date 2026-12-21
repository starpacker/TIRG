"""Actual orbit sum for the two lowest fresh-leg counts on the interpolation grid."""
from pure import *
def measure(symbol,dest,save):
    ii,paths,count=info(symbol,dest)
    lag=rule()
    out=np.zeros((10,11,91));stats=np.zeros(10,'u8')
    with setup(ii,'small')as api:
        api.low.argtypes=[ct.c_void_p]*4+[ct.c_char_p]
        n=api.low(paths,lag.ctypes.data,out.ctypes.data,stats.ctypes.data,
                  os.fsencode(save)if save else None)
        assert n==count,n
    assert not out[:,:,1::2].any()
    v=out.sum(axis=(1,2))
    return dict(norm=np.sqrt(v).tolist(),stats=stats.tolist(),
        bins=[[int(m),int(j),int(k),out[m,j,k]]for m,j,k in zip(*np.nonzero(out))])
if __name__=='__main__':print(json.dumps(measure(sys.argv[1],Path(sys.argv[2]),sys.argv[3]if len(sys.argv)>3 else None),separators=(',',':')))
