"""Fixed archive extraction and label sequestering. No classifier imports."""
from pathlib import Path
import argparse,hashlib,io,zipfile,zlib,struct,time,json,urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from sources import digest,save

URL='https://zenodo.org/api/records/17015366/files/Supplementary_Material.zip/content'
SIZE=9811911709
DIR_SHA='6bf358fc2673384d270e8013c19be0712b111cb1719158138ba7aa10d536589f'
N=3_000_000
POWERS=['0.14','0.25','0.46']
TIMES=['0.1','0.15','0.21','0.31','0.45','0.65','0.95','1.38','2.0']
ROOT=Path('data/trap')
def read_at(p,n):
    q=p+n-1
    for j in range(6):
        try:
            req=urllib.request.Request(URL,headers={'Range':f'bytes={p}-{q}'})
            with urllib.request.urlopen(req,timeout=200) as r:
                assert r.status==206 and r.headers['Content-Range']==f'bytes {p}-{q}/{SIZE}'
                b=r.read()
                assert len(b)==n
                return b
        except Exception:
            if j==5:raise
            time.sleep(1<<j)
def directory():
    ROOT.mkdir(exist_ok=True,parents=True)
    f=ROOT/'central'
    if not f.exists():f.write_bytes(read_at(9811869999,41612))
    b=f.read_bytes()
    assert digest(b)==DIR_SHA
    n=b.count(b'PK\x01\x02')
    foot=struct.pack('<4s4H2LH',b'PK\x05\x06',0,0,n,n,len(b),0,0)
    with zipfile.ZipFile(io.BytesIO(b+foot)) as z:return {e.filename:e for e in z.infolist()}

def specs(versions):
    for v in versions:
        for p in POWERS:
            yield f'Calibration/Position_powerPD={p}V_version={v}.npy',0,p,v
        for amp in (10,1):
            for t in TIMES:
                yield f'Protocols/LinearProtocol_deltalambda={amp}lambdai_duration={t}taur_version={v}.npy',amp,t,v

def bitstream(x):
    assert x.shape==(N,) and np.isfinite(x).all()
    center=int(np.clip(np.rint(50*x.astype(np.float64).mean()),-100,100))
    b=np.abs(x.astype(np.float64)-center/50)>.100
    return np.packbits(b,bitorder='little').tobytes(),center

def one(row,entries,folder):
    name,amp,dur,v=row
    e=entries['Supplementary_Material/Data/'+name]
    assert e.compress_type==8
    f=ROOT/(str(e.header_offset)+'.deflate')
    if not f.exists():
        x=read_at(e.header_offset,e.compress_size+1024)
        assert x[:4]==b'PK\x03\x04' and struct.unpack_from('<H',x,8)[0]==8
        l,m=struct.unpack_from('<HH',x,26)
        assert x[30:30+l].decode()==e.filename and 30+l+m<=1024
        y=x[30+l+m:30+l+m+e.compress_size]
        f.write_bytes(y)
    raw=zlib.decompress(f.read_bytes(),-15)
    assert len(raw)==e.file_size and zlib.crc32(raw)==e.CRC
    a=np.load(io.BytesIO(raw),allow_pickle=False)
    if amp:
        assert a.ndim==2 and a.shape[1]==2
        pos=a[:N,0]
    else:
        pos=a.squeeze()[:N]
    b,c=bitstream(pos)
    sha=digest(b)
    (folder/(sha+'.bits')).write_bytes(b)
    return dict(name=name,amp=amp,setting=dur,version=v,offset=e.header_offset,raw_sha=digest(raw),
                center=c,bit_sha=sha)

def main(series,jobs):
    entries=directory()
    versions={'first':range(3),'repeat':range(3,6)}[series]
    folder=Path('blind')/series
    folder.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures=[pool.submit(one,r,entries,folder) for r in specs(versions)]
        rows=[]
        for i,f in enumerate(futures):
            rows.append(f.result())
            if i%5==4:print('completed',i+1,'records',flush=True)
    ids=sorted(r['bit_sha'] for r in rows)
    assert len(set(ids))==len(ids)==63
    assert sorted(f.stem for f in folder.glob('*.bits'))==ids
    save(ROOT/(series+'.key'),rows)
    print('sealed key digest',digest((ROOT/(series+'.key')).read_bytes()))
if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('series',choices=['first','repeat'])
    q.add_argument('--jobs',type=int,default=4)
    a=q.parse_args()
    main(a.series,a.jobs)
