"""Fingerprint the original nine projected pre-drift tables against the fixed input.
Only ephemeral arrays are written in a fresh temporary directory."""
from guarded_times import *
import tempfile,ctypes as ct
from pure import rule
from math import comb
def testweights():
    W=rule()
    err=peak=d(0);l1=d(0)
    for n in range(10):
        for k in range(9*n+1):
            x=(d('2.974')*n+9*k)/378-1
            vals=[d(1),x]
            for j in range(2,9):vals.append(2*x*vals[-1]-vals[-2])
            ref=wave(9)[1].T@np.array(vals,object)
            l1=max(l1,sum(abs(a)for a in ref))
            for y,v in zip(ref[::-1],W[n,k]):
                err=max(err,abs(d(float(v))-y))
                peak=max(peak,abs(y))
    assert err<d('1e-12')and l1<3 and peak<d('1.4')
    return dict(peak=str(peak),l1=str(l1),error=str(err))
def source(i,E,src,N,dest):
    cols,nu=old.merged(i,E,src,grid(9),N)
    head=root/(code(E)+'_scalar.json')
    meta=json.loads(head.read_bytes())['meta']
    root0=base/code(E)
    vals=[(p,b,tuple(r))for p,b,r in json.loads((root0/'vals.json').read_bytes())]
    T,nu=old.assign(E,src,vals,N)
    hh=sha256();hv=sha256()
    for row in T.values():hh.update(row.tobytes())
    assert hh.hexdigest()==meta['T']
    for j in dict.fromkeys(E):
        c=cols if j==i else old.merged(j,E,src,grid(9),N)[0]
        for m in range(c.shape[1]):hv.update(np.ascontiguousarray(c[:,m]).tobytes())
    assert hv.hexdigest()==meta['nine']
    del cols,T
    old.prepare(i,E,src,N,dest,grid(9))
def match(label):
    i=f.root['acd'.index(label)]
    info=json.loads((root.parent/'density_insert'/(label+'9.json')).read_bytes())
    N=old.f.Nodes(10)
    rows=[]
    with tempfile.TemporaryDirectory(prefix='tirg-nine-guard-')as tmp:
        paths={E:Path(tmp)/code(E)for E in groups()if i in E}
        for E,path in paths.items():source(i,E,groups()[E],N,path)
        dst=Path(tmp)/'check.bin'
        for j in range(9):
            with old.setup(i)as api:
                for E,path in paths.items():n=old.feed(api,i,E,path,9,j)
                sums=np.zeros((8,4))
                counts=np.zeros(8,'u8')
                assert n==api.display(sums.ctypes.data,counts.ctypes.data,os.fsencode(dst))
            digest=old.digest(dst)
            print(label,j,n,digest==info[j]['sha256'],flush=True)
            assert digest==info[j]['sha256']
            assert np.array_equal(np.asarray(info[j]['squared']),sums)
            rows.append(digest)
            dst.unlink()
    return rows
if __name__=='__main__':
    print(testweights(),flush=True)
    labels=sys.argv[1]if len(sys.argv)>1 else'acd'
    payload={s:match(s)for s in labels}
    if labels=='acd':
        path=root/'matching.json'
        if '--write'in sys.argv:
            with path.open('x')as g:json.dump(payload,g,indent=1);g.write('\n')
        assert payload==json.loads(path.read_bytes())
