"""Fetch existing public raw clips, stream to disk and check publisher MD5."""
import argparse, hashlib, urllib.request
from pathlib import Path
CHECK={'live':'e789517a8d93f1852ee9b892cf2556ca','de':'feca1cbc1395d568733d6eca5b287114'}

def fetch(root,g):
    p=Path(root)/(g+'.zip')
    p.parent.mkdir(exist_ok=True,parents=True)
    if not p.exists():
        part=p.with_suffix('.part')
        url='https://zenodo.org/records/15098911/files/'+p.name+'?download=1'
        with urllib.request.urlopen(url,timeout=300) as response, part.open('wb') as fout:
            while data:=response.read(1<<20):
                fout.write(data)
        if digest(part,'md5')!=CHECK[g]:
            raise ValueError('unexpected movie archive')
        part.rename(p)
    assert digest(p,'md5')==CHECK[g]
    return p

def digest(p,mode):
    h=hashlib.new(mode)
    with p.open('rb') as f:
        while data:=f.read(1<<20):
            h.update(data)
    return h.hexdigest()

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('group',choices=CHECK)
    a.add_argument('--data',default='data')
    arg=a.parse_args()
    print(digest(fetch(arg.data,arg.group),'sha256'))
