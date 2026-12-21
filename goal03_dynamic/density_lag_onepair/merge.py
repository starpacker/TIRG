"""Collect actual signed sixth-degree words, including the complete lag response."""
from input6 import *
from numpy.lib.format import open_memmap
def parts(s):return (s,s+'c','dac'if s=='a'else 'ddc')
def assemble(w,s):
    size=json.loads((owner/'size.json').read_bytes())[s]['count'][6]
    i=f.root['acd'.index(s)]
    ids0=np.load(w/(s+'_compressed.npz'))['key']
    ids=np.sort(ids0>>2)
    assert (ids0%4==0).all()and np.min(np.diff(ids))>0
    del ids0
    for t in parts(s)[1:]:
        with np.load(w/(t+'_compressed.npz'))as Z:ids=np.union1d(ids,Z['key']>>2)
    assert len(ids)<=size
    size=len(ids)
    with (w/(s+'6ids.npy')).open('xb')as fp:np.save(fp,ids)
    keys={};new=w/(s+'6T.npy')
    assert not new.exists()
    T=open_memmap(new,mode='w+',dtype='f8',shape=(size,30))
    for tag in parts(s):
        with np.load(w/(tag+'_compressed.npz'))as Z:
            codes=Z['key']
            data=Z['data']
            L=Z['L']
            assert data.shape==(len(codes),L.shape[-1])
            for mask in range(L.shape[0]):
                hit=np.flatnonzero(codes%4==mask)
                for lo in range(0,len(hit),4000):
                    row=hit[lo:lo+4000]
                    h=codes[row]>>2
                    p=np.searchsorted(ids,h)
                    assert np.array_equal(ids[p],h)
                    k=K[digest(h,6)].sum(axis=1).astype(int)
                    assert k.min()>0 and k.max()<=54
                    T[p]+=np.einsum('ntu,nu->nt',L[mask,k-1],data[row])
            keys[tag]=dict(words=len(data),events=int(Z['events']),rank=data.shape[1],tail=float(Z['loss']))
            print(tag,keys[tag],flush=True)
            del codes,data,L,hit
        T.flush()
    gram=np.zeros((30,30))
    for a in range(0,size,24000):
        sl=slice(a,a+24000)
        n,_,mass=metrics(ids[sl],i)
        assert min(n)==max(n)==6
        gram+=T[sl].T@(mass[:,None]*T[sl])
    rate=float((np.sqrt(np.diag(gram)).reshape(3,10)@f.Nodes(10).w).sum())
    print(s,len(ids),rate,flush=True)
    with (w/(s+'6meta.json')).open('x')as g:
        json.dump(dict(rows=size,parts=keys,gram=gram.tolist(),integral=rate),g,separators=(',',':'))
def read(w,s):
    ids=np.load(w/(s+'6ids.npy'),mmap_mode='r')
    W=np.load(w/(s+'6T.npy'),mmap_mode='r')
    meta=json.loads((w/(s+'6meta.json')).read_bytes())
    return ids,W,meta
if __name__=='__main__':
    for s in sys.argv[2:]or 'ad':assemble(Path(sys.argv[1]),s)
