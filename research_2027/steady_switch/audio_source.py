"""Retrieve selected complete WAV members only. Read central directory and verify each CRC."""
import urllib.request as url, zipfile, time, io, math, hashlib, sys
from pathlib import Path
import numpy as np
from scipy.io import wavfile
from scipy.signal import resample_poly
from concurrent.futures import ThreadPoolExecutor
from seal import D,dump
SIZES={1:1844836808,2:1846858775,3:1812485160,4:1814636803,5:1868564241,6:1568774537}
def chunk(name,start,end):
    for i in range(8):
        src=['https://zenodo.org/records/18892811/files/'+name,
             'https://zenodo.org/api/records/18892811/files/'+name+'/content',
             'https://zenodo.org/records/18892811/files/'+name+'?download=1'][i%3]
        try:
            req=url.Request(src,headers={'Range':f'bytes={start}-{end}'})
            with url.urlopen(req,timeout=160) as reply:
                assert reply.status==206 and reply.headers['content-range'].startswith(f'bytes {start}-{end}/')
                b=reply.read()
                if len(b)==end-start+1:return b
        except Exception as e:
            print(name,start,i,type(e).__name__,str(e)[:60],flush=True)
            time.sleep(min(2**i,30))
    raise OSError(name,start,end)
def archive(i):
    p=D/f'wav-20240328T091611Z-{i:03}.zip'
    if not p.exists():
        tail=chunk(p.name,SIZES[i]-65536,SIZES[i]-1)
        with open(p,'wb') as f:
            f.seek(SIZES[i]-len(tail))
            f.write(tail)
    return p
def members():
    for i in [1,4,5,6]:
        p=archive(i)
        with zipfile.ZipFile(p) as z:
            for a in z.infolist():
                if a.filename.startswith(('wav/T0F','wav/TloT0F')) and a.filename.endswith('-1.wav'):
                    yield p,a
class Slice(io.BytesIO):
    def __init__(self,raw,off,tail,size):
        super().__init__(raw)
        self.off=off
        self.tail=tail
        self.size=size
        self.pos=0
    def seek(self,n,whence=0):
        self.pos=[0,self.pos,self.size][whence]+n
        return self.pos
    def tell(self):return self.pos
    def read(self,n=-1):
        if self.pos>=self.size-len(self.tail):
            i=self.pos-(self.size-len(self.tail))
            out=self.tail[i:] if n<0 else self.tail[i:i+n]
        else:
            assert self.pos>=self.off
            super().seek(self.pos-self.off)
            out=super().read(n)
        self.pos+=len(out)
        return out
def extract(item):
    p,a=item
    q=D/Path(a.filename).stem
    if q.with_suffix('.json').exists():return
    start=a.header_offset
    end=min(p.stat().st_size-1,start+1024+a.compress_size)
    raw=chunk(p.name,start,end)
    with p.open('rb') as f:
        f.seek(-65536,2)
        tail=f.read()
    with zipfile.ZipFile(Slice(raw,start,tail,p.stat().st_size)) as z:
        body=z.read(a.filename)
    del raw
    rate,x=wavfile.read(io.BytesIO(body))
    assert x.ndim==2 and x.shape[1]>=4 and len(x)>=60*rate,(rate,x.shape)
    g=math.gcd(rate,2000)
    mono=resample_poly(x[:rate*60,3].astype(float),2000//g,rate//g)
    assert np.isfinite(mono).all() and len(mono)==120000
    np.save(q.with_suffix('.npy'),mono)
    dump(q.with_suffix('.json'),dict(sha256=hashlib.sha256(body).hexdigest(),fs=rate,shape=list(x.shape),crc=a.CRC))
    print('cached',len(list(D.glob('T*.json'))),flush=True)
def get():
    todo=list(members())
    assert len(todo)==81
    failed=[]
    with ThreadPoolExecutor(4) as pool:
        tasks=[pool.submit(extract,item) for item in todo]
        for job in tasks:
            try:job.result()
            except Exception as e:
                print('fail',repr(e),flush=True)
                failed.append(e)
    if failed:raise failed[0]
if __name__=='__main__':get()
