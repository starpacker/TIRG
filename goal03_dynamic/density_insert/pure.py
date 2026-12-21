"""Last-drift pure-creation norm estimates from a common interpolated field."""
from sample import *
def info(symb,dest):
    name=here_insert/(symb+'9.json')
    refs=json.loads(name.read_bytes())
    ii=next(i for i in f.root if f.abc[i]==symb)
    paths=(ct.c_char_p*9)()
    for j,r in enumerate(refs):
        fn=dest/f'{symb}9_{j}'
        assert digest(fn)==r['sha256']
        paths[j]=os.fsencode(fn)
    return ii,paths,sum(refs[0]['rows'])
def rule():
    x=grid(9)/378-1
    z=(np.arange(10)[:,None]*2.974+9*np.arange(82)[None,:])/378-1
    return np.ascontiguousarray(ch.chebvander(z,8)@np.linalg.inv(ch.chebvander(x,8)))
def run(symbol,dest):
    ii,paths,count=info(symbol,dest)
    lag=rule()
    out=np.zeros((2,10,11,91))
    with setup(ii,'terminal')as api:
        api.stream.argtypes=[ct.c_void_p]*3
        n=api.stream(paths,lag.ctypes.data,out.ctypes.data)
        assert n==count,n
    assert not out[:,:,:,1::2].any()
    v=out.sum(axis=(2,3))
    return dict(norm=np.sqrt(v).tolist(),bins=[[int(i)+2,int(m),int(j),int(k),out[i,m,j,k]]for i,m,j,k in zip(*np.nonzero(out))])
if __name__=='__main__':print(json.dumps(run(sys.argv[1],Path(sys.argv[2])),separators=(',',':')) )
