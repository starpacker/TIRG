from low import *
import gzip
@cache
def orbits():
    raw=gzip.decompress((base.parent/'density_patch/operator.gz').read_bytes())
    n=int.from_bytes(raw[:8],'little')
    keys=[bytes.fromhex(k)for k in json.loads(raw[8:8+n])[1]if len(k)==10]
    assert len(keys)==10745
    idx=np.full(comb(126,4),-1,dtype=np.int32)
    maps=[bytes.maketrans(bytes(range(123)),bytes(
        M.idx[tuple(p[j]*k[i[j]] for j in range(3))]for k in M.K))
          for i in permutations(range(3))for p in product((-1,1),repeat=3)]
    labels=[]
    for i,h in enumerate(keys):
        words={bytes(sorted(h.translate(m)))for m in maps}
        assert min(words)==h
        labels.append((h.hex(),len(words)))
        for g in words:
            assert not any(map(sum,zip(*(M.K[j]for j in g))))
            code=sum(comb(j+v,v+1)for v,j in enumerate(g[:4]))
            assert idx[code]==-1
            idx[code]=i
    return idx,labels
def fifth(lib,data):
    mapping,labels=orbits()
    n=np.array([len(x[0])for x in data],np.int32)
    H,V,E=[(ct.c_void_p*7)(*(x[i].ctypes.data for x in data))for i in range(3)]
    out=np.zeros((20000,4),dtype=np.uint64)
    lib.rank5.argtypes=[ct.c_void_p]*6
    lib.rank5.restype=ct.c_int
    assert not lib.rank5(mapping.ctypes.data,n.ctypes.data,H,V,E,out.ctypes.data)
    return [[word,count,int.from_bytes(d[:2].tobytes(),'little',signed=True),
               int.from_bytes(d[2:].tobytes(),'little')]for (word,count),d in zip(labels,out)]
def run(lib,cam,s):
    start=time.process_time()
    data=list(inputs(cam,s))
    table=fifth(lib,data)
    mass=sum(F(16*(abs(v)+e)**2*M.fact(bytes.fromhex(h)),count*S**4)for h,count,v,e in table)
    print(cam,s,'mass',float(mass),'CPU',time.process_time()-start,flush=True)
    return table
if __name__=='__main__':
    with native('fifth.c')as lib:
        for cam in 'AB':
            for s in (1,-1):
                d=run(lib,cam,s)
                file=base/(cam+str(s)+'_five.json.gz')
                raw=json.dumps(d,separators=(',',':')).encode()
                if file.exists():assert gzip.decompress(file.read_bytes())==raw
                else:
                    with file.open('xb')as f:f.write(gzip.compress(raw,compresslevel=5,mtime=0))
