"""Emit all degree six sources with and without the simultaneous rank 1..5 control."""
from five import *
ROW6=np.dtype([('h','u1',6),('pad','u1',2),('f','<f8'),('combined','<f8')])
limit=165966
def coefficients():
    ops=raw()
    g=np.zeros(1)
    h=np.zeros((limit,6),np.uint8);raw6=np.zeros(limit)
    keys,_=table()
    psi=json.loads((home/'five.json').read_bytes())['psi']
    trial=np.zeros(len(psi),hdtype)
    for j,(H,v)in enumerate(zip(keys[1:],psi)):
        trial[j]['n']=len(H)
        trial[j]['h'][:len(H)]=tuple(H)
        trial[j]['c']=v
    with library(sixth=True)as api:
        assert api.setup6(ct.c_void_p(sym.ctypes.data))==1
        for E in sorted(groups(),key=len):
            name=code(E)
            dest,note=paths(E)
            info=json.loads(note.read_bytes())
            src=np.fromfile(dest,hdtype)
            assert sha256(src.tobytes()).hexdigest()==info['sha256']
            _,calls=contract(api.apply,E,g,ops,src,low=raw6)
            print(name,calls,np.linalg.norm(raw6),flush=True)
        net=raw6.copy()
        _,calls=contract(api.apply,(),g,ops,trial,low=net)
        count=api.dump6(ct.c_void_p(h.ctypes.data))
        print('control',calls,count,np.linalg.norm(net),flush=True)
        assert 0<count<=limit
    idx=np.lexsort(h[:count,::-1].T)
    x=np.zeros(count,ROW6)
    x['h']=h[idx]
    x['f']=raw6[idx]
    x['combined']=net[idx]
    return x
def summary(x):
    H=x['h']
    assert np.all(H[:,1:]>=H[:,:-1])
    assert np.all(f.ix[H].sum(axis=1)==0)
    v=np.prod(iv[H],axis=1)
    for j in range(1,6):v*=1+(H[:,:j]==H[:,j,None]).sum(axis=1)
    stab=np.zeros(len(H),int)
    for g in sym:
        u=np.sort(g[H],axis=1)
        stab+=np.all(H==u,axis=1)
    assert min(stab)>0 and np.all(48%stab==0)
    v*=stab/48.
    rates=q[H].sum(axis=1)/1000.
    out={}
    for a in ('f','combined'):
        sq=x[a]**2*v
        out[a]=dict(norm2=float(sq.sum()),negative2=float((sq/rates).sum()),peak=float(np.max(abs(x[a]))))
    return dict(rows=len(H),**out)
def main():
    dest=base/'six.bin';saved=home/'six.json'
    if '--fast'in sys.argv:
        x=np.fromfile(dest,ROW6)
    else:
        x=coefficients()
        if not dest.exists():
            with dest.open('xb')as stream:x.tofile(stream)
    info=summary(x)
    print(info)
    if '--store'in sys.argv:
        with saved.open('x',encoding='ascii')as g:json.dump(info,g,indent=1);g.write('\n')
    else:
        old=json.loads(saved.read_bytes())
        assert old['rows']==info['rows']
        for k in ('f','combined'):
            for j in old[k]:
                np.testing.assert_allclose(info[k][j],old[k][j],rtol=3e-8)
if __name__=='__main__':main()
