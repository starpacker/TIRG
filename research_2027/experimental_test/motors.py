"""Frozen four-aperture transfer test in two new archives. See MOTOR_FREEZE_ZH.md."""
import argparse,hashlib,json,math,sys,subprocess,urllib.request
from pathlib import Path
import numpy as np
import frozen as f
import sectors

REV='5810d9273746c55575e506b217d6bdbed682a672'
PYREV='8e1079d55441ade81aff7c4074594ca9b1d5b48e'
KS=range(1,201)
MAX_BLOCKS=200
NC=2000001**2
FAMILY=(2*(1+2*MAX_BLOCKS)+6)*NC*len(KS)*2
CUT=math.log(FAMILY/.01)

def download(url,path,expected):
    path.parent.mkdir(exist_ok=True,parents=True)
    if path.exists():
        data=path.read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=300) as r:
            data=r.read()
    assert len(data)==expected
    if not path.exists():
        path.write_bytes(data)
    return hashlib.sha256(data).hexdigest()

def evaluate(x,y):
    x,y=np.ravel(x).astype(float),np.ravel(y).astype(float)
    if not (len(x)==len(y)>=402 and np.isfinite(x).all() and np.isfinite(y).all()):
        return dict(n=len(x),passed=False,reason="invalid input")
    center=[max(-1000000,min(1000000,round(100*float(v.mean())))) for v in (x,y)]
    b=sectors.bits(x-center[0]/100,y-center[1]/100)
    fits=[z for k in KS if (z:=sectors.evaluate(b,k)) is not None and z['tv']<=.002]
    best=max(fits,key=lambda z:z['L'],default=None)
    return dict(n=len(x),center_hundredths=center,high=int(b.sum()),eligible=len(fits),best=best,
                passed=bool(best and best['L']>=CUT),passing=[z['k'] for z in fits if z['L']>=CUT])

def bead(path):
    raw=subprocess.check_output(['ffmpeg','-nostdin','-v','error','-xerror','-threads','1',
        '-protocol_whitelist','file','-i',str(path),'-map','0:v:0','-threads','1','-f','rawvideo',
        '-pix_fmt','gray','-fps_mode','passthrough','pipe:1'])
    images=np.frombuffer(raw,dtype=np.uint8).reshape(60000,19,19)
    xx=np.arange(19)
    records=[]
    for side in (1,-1):
        data=[]
        for start in range(0,60000,2000):
            im=images[start:start+2000].astype(float)
            w=np.maximum(side*(im-im.mean(axis=(1,2),keepdims=True)),0)**2
            z=w.sum(axis=(1,2))
            w[z==0,:,:]=1
            data.append(np.column_stack((w.sum(axis=1)@xx,w.sum(axis=2)@xx))/w.sum(axis=(1,2))[:,None])
        records.append(evaluate(*np.vstack(data).T))
    return records

def video(root):
    results=[]
    for j in range(1,4):
        path=root/('pybrat%d.avi'%j)
        h=download('https://raw.githubusercontent.com/nbnnpl01/PY-BRAT/'+PYREV+
                   '/examples/%d.avi'%j,path,24728306)
        rows=bead(path)
        results.append(dict(id=j,sha256=h,projections=rows,passed=any(r['passed'] for r in rows)))
    n=sum(r['passed'] for r in results)
    return dict(n=n,success=n>=2,records=results)

def nord(root):
    from motor_reader import load_motor
    name='file2000res.npy.7z'
    path=root/name
    h=download('https://raw.githubusercontent.com/SMADynamics/BFM_radial_fluct/'+REV+'/'+name,path,86518504)
    source=load_motor(path)
    records=[]
    for key in (20,29):
        x,y,rate=source[key]
        assert float(rate)==10000
        full=evaluate(x,y)
        blocks=[]
        for n in (10000,100000):
            for j in range(min(MAX_BLOCKS,len(x)//n)):
                z=evaluate(x[j*n:(j+1)*n],y[j*n:(j+1)*n])
                if z['passed']:
                    blocks.append(dict(length=n,offset=j*n,**z))
        records.append(dict(id=key,full=full,n_local=len(blocks),
            example=max(blocks,key=lambda z:z['best']['L'],default=None),
            hits=[[z['length'],z['offset'],z['best']['k'],z['best']['L']] for z in blocks]))
    return dict(sha256=h,success=any(r['full']['passed'] for r in records),
                local_both=all(r['n_local']>0 for r in records),records=records)

def run(which,root,out):
    out.mkdir(exist_ok=True,parents=True)
    a=(nord if which=='nord' else video)(root)
    f.save(dict(M=FAMILY,cut=CUT,**a),out/(which+'.json'))
    print(which,CUT,{k:v for k,v in a.items() if k!='records'})

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('study',choices=['video','nord'])
    a.add_argument('--data',default='data')
    a.add_argument('--out',default='out')
    arg=a.parse_args()
    run(arg.study,Path(arg.data),Path(arg.out))
