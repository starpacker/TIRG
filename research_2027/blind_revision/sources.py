"""Only local file reads once inputs are pinned, no analysis here."""
import urllib.request,hashlib,time
from pathlib import Path
import json
OPT='5954c090060699a02566767d4ffe625b884c72c4'
BASE='https://raw.githubusercontent.com/softmatterlab/OpticalTweezersTutorial/'+OPT+'/'
RING='sec_4_5_statistical_physics/Fluctuation_dissipation_relation_for_NESS/data/trajNESS_data.txt'
AVI='https://zenodo.org/api/records/18635165/files/638_3-2.avi/content'

def digest(blob):
    return hashlib.sha256(blob).hexdigest()

def obtain(name,url,check):
    path=Path('data')/name
    path.parent.mkdir(exist_ok=True)
    for attempt in range(4):
        try:
            if path.exists():x=path.read_bytes()
            else:
                with urllib.request.urlopen(url,timeout=150) as r:x=r.read()
            assert check(x),name
            if not path.exists():path.write_bytes(x)
            return path,digest(x)
        except Exception:
            if attempt==3 or path.exists():raise
            time.sleep(2**attempt)

def git(name,where,sha):
    return obtain(name,BASE+where,lambda x:hashlib.sha1(b'blob %d\0'%len(x)+x).hexdigest()==sha)

def get_ring():
    return git('ring.txt',RING,'b1ac3e0ac205d362d6cf8e65b98203c84d0a26ac')

def get_movie():
    return obtain('638_3-2.avi',AVI,lambda x:hashlib.md5(x).hexdigest()=='bf4b965641555c38d294d5b009cc57e7')

def save(name,x):
    Path(name).write_text(json.dumps(x,allow_nan=False,indent=2)+'\n')
