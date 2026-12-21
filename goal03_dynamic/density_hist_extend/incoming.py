"""Produce a reusable incoming incidence table for exact stationary dual multiplication."""
import sys,gzip,json,struct
from pathlib import Path
from zlib import crc32
import numpy as np
from hashlib import sha256
home=Path(__file__).resolve().parent
def read(path):
    p=home.parent/(path+'.json')
    return json.loads(p.read_bytes()if p.exists()else gzip.decompress((home.parent/(path+'.json.gz')).read_bytes()))
def wordlist(w):
    neg=[bytes.fromhex(h)for h,*_ in read('density_hist_band/rows')if len(h)<=24]
    assert len(neg)==6051
    data=(w/'words.bin').read_bytes()
    assert sha256(data).hexdigest()=='29d74b32713157fc5f74024f1475d4eb8016c527912a2775651907006ffe4218'
    i=0;h0=[]
    while i<len(data):
        n=data[i];h0.append(data[i+1:i+n+1]);i+=1+n
    assert i==len(data)and len(h0)==176058
    data=json.loads(gzip.decompress((w/'A.json.gz').read_bytes()))
    words=neg+h0+[bytes.fromhex(a[0])for a in data]
    assert len(set(words))==len(words)
    return words
def build(w,space):
    words=wordlist(w)
    tables=[{}for _ in range(128)]
    for i,h in enumerate(words):
        k=h.replace(bytes([61]),b'')
        key=bytes([len(h)-len(k)])+bytes(1+x for x in k)
        tables[crc32(k)%128][key.ljust(16,b'\0')]=i
    assert sum(map(len,tables))==len(words)
    meta=read('density_high/checked')['source']
    assert json.loads((space/'head.json').read_bytes())==meta
    path=w/'edges.bin';f=path.open('xb')if not path.exists()else None
    try:
        count=mass=touch=0
        sums=[0]*13
        out=sha256()
        for j,tab in enumerate(tables):
            blob=(space/f'p{j}').read_bytes()
            count+=len(blob)//32
            buf=bytearray()
            for h,x,t in struct.iter_unpack('<16sqq',blob):
                mass+=t*t
                if h not in tab:continue
                i=tab[h]
                assert (x>0)==(i<6051) and 0<abs(x)<=7959
                buf.extend(struct.pack('<iiq',i,abs(x)-1,t))
                sums[len(words[i])]+=1
            out.update(buf)
            if f:f.write(buf)
            touch+=len(buf)//16
    finally:
        if f:f.close()
    assert count==meta['entries']and mass==meta['norm2']
    assert out.digest()==sha256(path.read_bytes()).digest()
    print(len(words),touch,sums,out.hexdigest())
if __name__=='__main__':build(*map(Path,sys.argv[1:3]))
