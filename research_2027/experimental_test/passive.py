"""Second, physical negative control. Does not modify the algae protocol."""
import argparse
import hashlib
import math
import urllib.request
from pathlib import Path
import numpy as np
from scipy.io import loadmat
import frozen as f

REV = '5954c090060699a02566767d4ffe625b884c72c4'
ROOT = 'https://raw.githubusercontent.com/softmatterlab/OpticalTweezersTutorial/'+REV+'/sec_3_calibration/data/'
BLOBS = ('432c61ebc7ab6c8b8c76bffa72d1e01be29b8690','1b432e0360fe5b515bd093ffe7161649ea7b088f',
         '108c8b909fda60d78799a885cecbe9f78614c2bf')
M = 15*100*3*2*20001*37
CUT = math.log(M/.01)

def fetch(root, i):
    name = 'Data_x_positions_Exp_'+'I'*(i+1)+'.mat'
    path = Path(root)/name
    path.parent.mkdir(exist_ok=True, parents=True)
    if not path.is_file():
        with urllib.request.urlopen(ROOT+name,timeout=240) as response:
            raw=response.read()
    else:
        raw=path.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==BLOBS[i]
    if not path.is_file():
        path.write_bytes(raw)
    x=loadmat(path,variable_names=['x'])['x']
    assert x.shape==(1000000,5) and np.all(np.isfinite(x))
    return x,hashlib.sha256(raw).hexdigest()

def one(x):
    m=float(np.median(x))
    r=max(-24,min(12,math.floor(math.log10(abs(m)))-3)) if m else 0
    j=max(-10000,min(10000,round(m/10.**r)))
    b=x>=j*10.**r
    grid=[f.scores(b,k) for k in f.KS]
    z=max(max(max(t) for t in a['logs']) for a in grid)
    return dict(scale=r,j=j,plus=float(b.mean()),flips_1=grid[0]['pair'][1],
                flips_100=grid[-1]['pair'][1],eligible=sum(a['eligible'] for a in grid),
                max_logE=z,alarm=z>=CUT,unadjusted_algae_cut=z>=f.CUT,
                simultaneous=max((a['L'] for a in grid if a['eligible']),default=None))

def run(data,out):
    records=[]
    for i in range(3):
        x,h=fetch(data,i)
        records.append(dict(experiment=i+1,sha256=h,records=[one(a) for a in x.T]))
    total=sum(a['alarm'] for g in records for a in g['records'])
    Path(out).mkdir(exist_ok=True,parents=True)
    f.save(dict(M=M,cut=CUT,alarms=total,experiments=records),Path(out)/'passive.json')
    print(total,'alarms; max logE',max(a['max_logE'] for g in records for a in g['records']))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',default='data')
    p.add_argument('--out',default='out')
    a=p.parse_args()
    run(a.data,a.out)
