"""Read explicitly bounded NPY prefixes from the public ZIP64. No whole-file CRC claim."""
from pathlib import Path
import hashlib,io,zlib,struct,urllib.request,argparse
import numpy as np
import math
import frozen as f
import sectors, inertial

URL="https://zenodo.org/api/records/20088460/files/data%20(2).zip/content"
POS=[9106189662,10385453902,14888707793,16263966351,22231509965]
NAME=['DeltaMotAB_Motor'+str(i) for i in range(1,5)]+['Stuck_Rod']
N=7500000
# Five recordings, full 30 s + three nonoverlapping 10 s, 2 sector tests & 6 sign tilts
M=5*4*(200*2+4999*6)
CUT=math.log(M/.01)

def prefix(root,j):
    path=root/(NAME[j]+('.npy' if j==4 else '.npy30'))
    if not path.exists():
        root.mkdir(exist_ok=True,parents=True)
        first=POS[j]
        # Fixed 128 MiB range, plus local ZIP header. Hash the uncompressed prefix.
        last=first+(132075913+2048 if j==4 else 128*1024**2+2047)
        req=urllib.request.Request(URL,headers={'Range':f'bytes={first}-{last}'})
        with urllib.request.urlopen(req,timeout=300) as response:
            if response.status!=206 or response.headers['Content-Range']!=f'bytes {first}-{last}/34248442053':
                raise ValueError('wrong ZIP range')
            header=response.read(30)
            assert header[:4]==b'PK\x03\x04' and struct.unpack_from('<H',header,8)[0]==8
            fn,ex=struct.unpack_from('<HH',header,26)
            name=response.read(fn).decode()
            assert name=='data/Data/main_motors/phi_unwrapped/'+NAME[j]+'.npy'
            response.read(ex)
            payload=zlib.decompressobj(-15).decompress(response.read(),172000080 if j==4 else N*16+1024)
        path.write_bytes(payload)
    raw=path.read_bytes()
    if j==4:
        assert len(raw)==172000080 and zlib.crc32(raw)==0xceb811f3
    stream=io.BytesIO(raw)
    version=np.lib.format.read_magic(stream)
    read={(1,0):np.lib.format.read_array_header_1_0,(2,0):np.lib.format.read_array_header_2_0}[version]
    shape,order,dtype=read(stream)
    assert dtype.kind=='f' and dtype.itemsize==8 and not order
    if j==4:
        assert shape==(2,10749997)
        a=np.frombuffer(raw,dtype=dtype,offset=stream.tell()).reshape(shape).T[:N]
        used=raw
    else:
        assert len(shape)==2 and shape[0]>=N and shape[1]==2
        a=np.frombuffer(raw,dtype=dtype,count=N*2,offset=stream.tell()).reshape(-1,2)
        used=raw[:stream.tell()+N*2*dtype.itemsize]
    assert np.allclose(np.diff(a[:,0]),4e-6,rtol=1e-6,atol=1e-12), 'irregular clock'
    x=a[:,1]
    assert np.isfinite(x).all()
    return np.deg2rad(x[::25].astype(float)),hashlib.sha256(used).hexdigest(),len(used)

def measure(v):
    a=np.cos(2*v)
    b=a>=0
    flags=sectors.bits(a,np.sin(2*v))
    grid=[sectors.evaluate(flags,k) for k in range(1,201)]
    elig=[r for r in grid if r is not None and r['tv']<=.002]
    best=max(elig,key=lambda r:r['L'],default=None)
    sign=inertial.witness(b,5000,.1)
    motion=float(np.mean(b[100:]!=b[:-100]))
    return dict(flip10ms=motion,eligible=len(elig),best=best,sign=sign,
                alarm=bool((best and best['L']>=CUT) or sign['ms']>0))

def run(root,out,idx):
    inertial.CUT=CUT
    root,out=Path(root),Path(out)
    out.mkdir(exist_ok=True,parents=True)
    for j in idx:
        x,h,size=prefix(root,j)
        trials=[measure(x)]+[measure(y) for y in np.split(x,3)]
        alarm=any(t['alarm'] for t in trials)
        f.save(dict(M=M,cut=CUT,id=NAME[j],prefix_bytes=size,sha256=h,trials=trials,
                    any_alarm=alarm),out/(NAME[j]+'.json'))
        print(NAME[j],h,trials[0]['flip10ms'],alarm,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--data',default='data')
    a.add_argument('--out',default='out')
    a.add_argument('--only',type=int,choices=range(1,6))
    arg=a.parse_args()
    run(arg.data,arg.out,range(5) if arg.only is None else [arg.only-1])
