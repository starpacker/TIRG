"""Cross-check against direct early-times-times-last-drift expansion. Add L psi."""
from push import *
def independent(z,w):
    src=Path(tempfile.gettempdir())/'tirg-pre-d3'/'six.bin'
    q=np.fromfile(src,dtype='6u1,u2,f8,f8')
    a=np.bitwise_or.reduce(q['f0'].astype('u8')<<np.arange(35,-1,-7,dtype='u8'),axis=1)+(6<<56)
    assert len(set(a))==len(q)==len(z)
    ind=np.searchsorted(a[z0:=np.argsort(a)],z['tag'])
    j=z0[ind]
    assert np.array_equal(a[j],z['tag'])
    v=q['f2'][j]
    err=np.linalg.norm((z['live']-v)*np.sqrt(w))
    assert err<1e-8,err
    return dict(rows=len(q),error_l2=err,source=g.digest(src))
def weights(api,rows):
    out=np.zeros((len(rows),2))
    api.weight.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p]
    rc=api.weight(rows.ctypes.data,len(rows),out.ctypes.data)
    assert not rc,rc
    return out.T
def report(rows,w,lam):
    x=rows['live'];y=rows['full'];u=rows['update']
    cols=[x,y-x,y,u,y+u]
    return dict(norm2=[float(np.dot(w,t*t))for t in cols],
        neg2=[float(np.dot(w/lam,t*t))for t in cols],
        cross=[float(np.dot(w/lam,z*t))for z,t in [(x,y-x),(y,u)]])
def high(path,trial,dest):
    data=json.loads((here/'push.json').read_bytes())
    assert g.digest(path)==data['source']
    buf=np.fromfile(trial,dtype=field)
    trialref=json.loads((here/'floor.json').read_bytes())
    assert g.digest(trial)==trialref['control']
    with library('norms')as api:
        visits=np.empty((9,9),'u8')
        n=api.start(os.fsencode(path),6,7,visits.ctypes.data)
        assert n==sum(data['rows'][6:]),n
        n=api.update(buf.ctypes.data,len(buf))
        assert n==165966+2361188,n
        rows=export(api,n)
        with dest.open('xb')as f:rows.tofile(f)
        stats=dict(sha256=g.digest(dest),columns=['live','static_return','sum','control','residual'])
        for h in (6,7):
            z=rows[(rows['tag']>>56)==h]
            w,lam=weights(api,z)
            if h==6:stats['independent']=independent(z,w)
            stats[str(h)]=report(z,w,lam)
    return stats
if __name__=='__main__':print(json.dumps(high(*map(Path,sys.argv[1:4])),indent=1))
