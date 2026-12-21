"""Reconstruct the full interpolation pilot up to degree five."""
from pure import *
from account import metrics
def result(symbol,dest,name):
    ii,paths,count=info(symbol,dest)
    lag=rule()
    with setup(ii,'actual')as api:
        api.actual.argtypes=[ct.c_void_p]*2+[ct.c_char_p]*2
        n=api.actual(paths,lag.ctypes.data,os.fsencode(dest/(symbol+'small')),os.fsencode(name))
        assert n==count,n
    a=np.fromfile(name,dtype='u8,f8')
    z={}
    for m in range(1,6):
        v=a[(a['f0']>>56)==m]
        w=v['f0']%(1<<56)+sum(1<<(7*j)for j in range(m))
        deg,rate,var=metrics(w,ii)
        assert np.all(deg==m)
        z[str(m)]=[len(v),float(np.linalg.norm(v['f1']*np.sqrt(var)))]
    return dict(sha256=digest(name),norm=z)
if __name__=='__main__':print(json.dumps(result(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3])),indent=1))
