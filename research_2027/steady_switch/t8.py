"""A separate randomization for chamber measurements at nominal T8 turbulence."""
from audio_source import archive,extract
from concurrent.futures import ThreadPoolExecutor
from seal import order,D,P,write,dump
from pathlib import Path
import re,sys,json,zipfile
import numpy as np

def files():
    out={}
    for i in [1,2]:
        p=archive(i)
        with zipfile.ZipFile(p) as z:
            for a in z.infolist():
                s=Path(a.filename).stem
                if re.fullmatch('T8F(12|16|20|24|28)P[1-8]-1|TloT8F(16|20|24|28)-1|TloT8F12-2',s):
                    assert s not in out
                    out[s]=(p,a)
    assert len(out)==45,len(out)
    return dict(sorted(out.items()))

def prepare():
    P.mkdir(exist_ok=True)
    names=files()
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(extract,names.values()))
    idx,sign=order('t8',len(names))
    x=np.stack([np.load(D/(s+'.npy')) for s in names])[idx]
    x[sign<0,60000:]=x[sign<0,-1:59999:-1]
    dump(P/'t8_manifest.json',{s:json.loads((D/(s+'.json')).read_text()) for s in names})
    write('t8',x)
if __name__=='__main__':prepare()
