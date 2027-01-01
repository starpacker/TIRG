"""Pixel-only frame analysis for paired robustness, no trained landmarks."""
import argparse, csv, json, math, subprocess, tempfile, zipfile, shutil
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import frozen as f
from get_movie import fetch, digest

CUT=math.log(f.M*8/.01)

def reference(im):
    n,h,w=im.shape
    assert h*w<=500000
    light=im.astype(np.int64)*(h*w)-im.sum(axis=(1,2),keepdims=True,dtype=np.int64)
    x,y=np.arange(w,dtype=np.int64),np.arange(h,dtype=np.int64)
    # Use exact integer moments where int64 permits; fall back to Python ints.
    if 255*(h*w)**2*max(h,w)**3>2**63-1:
        light=light.astype(object)
    out=np.empty((n,8),bool)
    for j,z in enumerate([light,-light]):
        weight=np.maximum(z,0)
        cx,cy=weight.sum(1),weight.sum(2)
        raw=[cx.sum(1),cx@x,cy@y,cx@(x*x),cy@(y*y),(weight@x)@y,cx@(x**3),cy@(y**3)]
        m,a,b,c,d,e,g,i=[t.astype(object) for t in raw]
        out[:,4*j:4*j+4]=np.column_stack(((c-d)*m-a*a+b*b>=0,e*m-a*b>=0,
                     g*m*m-3*a*c*m+2*a**3>=0,i*m*m-3*b*d*m+2*b**3>=0))
    return out

def features(im):
    import ctypes as ct
    lib=Path(__file__).resolve().with_name('moments.so')
    if not lib.exists():return reference(im)
    fn=ct.CDLL(str(lib)).moments
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
    fn.restype=ct.c_int
    im=np.ascontiguousarray(im,dtype=np.uint8)
    n=len(im)
    raw=np.empty((n,2,8),np.int64)
    if fn(*im.shape,im.ctypes.data,raw.ctypes.data):return reference(im)
    out=np.empty((n,8),bool)
    for j in range(2):
        m,a,b,c,d,e,g,i=raw[:,j,:].T.astype(object)
        out[:,4*j:4*j+4]=np.column_stack(((c-d)*m-a*a+b*b>=0,e*m-a*b>=0,
                     g*m*m-3*a*c*m+2*a**3>=0,i*m*m-3*b*d*m+2*b**3>=0))
    return out

def frame_bits(path):
    info=json.loads(subprocess.check_output(['ffprobe','-v','error','-protocol_whitelist','file',
         '-select_streams','v:0','-show_entries','stream=width,height,nb_frames','-of','json',str(path)]))
    st=info['streams'][0]
    h,w=st['height'],st['width']
    frames=[]
    with subprocess.Popen(['ffmpeg','-nostdin','-v','error','-xerror','-threads','1',
        '-protocol_whitelist','file','-i',str(path),'-map','0:v:0','-threads','1','-f','rawvideo',
        '-pix_fmt','gray','-fps_mode','passthrough','pipe:1'],stdout=subprocess.PIPE) as proc:
        while raw:=proc.stdout.read(128*h*w):
            frames.append(features(np.frombuffer(raw,np.uint8).reshape(-1,h,w)))
    if proc.returncode:raise ValueError('ffmpeg decoding')
    ar=np.concatenate(frames)
    if 'nb_frames' in st and int(st['nb_frames'])!=len(ar):raise ValueError('frame count mismatch')
    if len(ar)<202:raise ValueError('short video')
    return ar, h,w

def score(b):
    a=[z for k in f.KS if (z:=f.scores(b,k))['eligible']]
    best=max(a,key=lambda z:z['L'],default=None)
    if best is None:return ''
    return ('%d/%s/%.9g'%(best['k'],f.LAM[best['index']],best['L'])),best['L']>=CUT

def analyze(task):
    p,s=task
    try:
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'clip.avi'
            with zipfile.ZipFile(p) as z,z.open(s) as clip,path.open('wb') as target:
                shutil.copyfileobj(clip,target)
            ar,h,w=frame_bits(path)
        summary=[score(b) or ('',False) for b in ar.T]
        return [s,len(ar),h,w,int(any(b for a,b in summary)),*[a for a,b in summary],'']
    except (OSError,ValueError,subprocess.CalledProcessError,zipfile.BadZipFile) as exc:
        return [s,'','','',0,*['']*8,type(exc).__name__+':'+str(exc)[:80]]

def run(group,root,out,jobs):
    p=fetch(root,group)
    print(group,digest(p,'sha256'),flush=True)
    with zipfile.ZipFile(p) as z:
        movies=sorted(s for s in z.namelist() if s.lower().endswith('.avi') and not any(
            u.startswith('.') or u=='__MACOSX' for u in s.split('/')))
    assert len(movies)==f.GROUPS[group][0],len(movies)
    out=Path(out)
    out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=jobs) as pool,(out/(group+'_pixels.csv')).open('w') as dest:
        writer=csv.writer(dest,lineterminator='\n')
        writer.writerow(['movie','frames','height','width','pass',
                         *[p+'_'+t for p in ('bright','dark') for t in ('xx_yy','xy','xxx','yyy')],'error'])
        count=0
        for i,row in enumerate(pool.map(analyze,[(p,s) for s in movies]),1):
            writer.writerow(row)
            dest.flush()
            count+=row[4]
            if i%10==0 or row[-1]:print(i,count,row[-1],flush=True)
        print('passed',count,'of',len(movies),'at',CUT)

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('group',choices=f.GROUPS)
    a.add_argument('--data',default='data')
    a.add_argument('--out',default='out')
    a.add_argument('--jobs',type=int,default=3)
    arg=a.parse_args()
    run(arg.group,arg.data,arg.out,arg.jobs)
