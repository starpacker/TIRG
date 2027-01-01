"""Independent acquisition. No temporal filtering or pulse correction."""
from sources import get_movie,save
import test3 as m
import math,subprocess,json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
KS=range(1,101)
PHASE=8
COUNTS=(2,3,4)
CENTERS=100001
TESTS=2*len(COUNTS)*PHASE*len(KS)*2*4*CENTERS**2
CUT=math.log(TESTS/.01)+1e-6

def stream(path):
    f=['-v','error','-protocol_whitelist','file']
    meta=json.loads(subprocess.check_output(['ffprobe']+f+['-select_streams','v:0','-show_entries',
        'stream=width,height,nb_frames,avg_frame_rate,codec_name','-of','json',str(path)]))['streams'][0]
    w,h=meta['width'],meta['height']
    assert w*h<1e6
    rows=[]
    with subprocess.Popen(['ffmpeg','-nostdin','-xerror']+f+['-threads','1','-i',str(path),'-map','0:v:0',
              '-pix_fmt','gray','-threads','1','-f','rawvideo','-fps_mode','passthrough','pipe:1'],stdout=subprocess.PIPE) as proc:
        while True:
            buf=proc.stdout.read(w*h*min(4096,max(1,10**6//(w*h))))
            if not buf:break
            im=np.frombuffer(buf,np.uint8).reshape(-1,h,w).astype(float)
            im-=im.mean(axis=(1,2),keepdims=True)
            coords=[]
            for side in (1,-1):
                mass=np.maximum(side*im,0)**2
                total=mass.sum(axis=(1,2))
                mass[total==0]=1
                total[total==0]=w*h
                coords.extend([(mass.sum(axis=1)@np.arange(w))/total,
                               (mass.sum(axis=2)@np.arange(h))/total])
            rows.append(np.column_stack(coords))
        assert proc.wait()==0
    x=np.vstack(rows)
    if 'nb_frames' in meta:assert len(x)==int(meta['nb_frames'])
    return x,meta

def sensor(turn,j,s):
    t=(turn+j/PHASE)%1
    w=.4/s
    return np.logical_or.reduce([(t>=i*(w+.04))&(t<i*(w+.04)+w) for i in range(s)])

def measure(v,mode,j,s):
    x,y=v[:,mode*2:mode*2+2].T
    origin=np.rint(np.array([x.mean(),y.mean()])*100).clip(0,CENTERS-1).astype(int)
    turn=np.arctan2(y-origin[1]/100,x-origin[0]/100)/(2*np.pi)
    bits=sensor(turn,j,s)
    return dict(mode=mode,j=j,arcs=s,center=origin.tolist(),**m.scan(bits,KS))

def analyze(args):
    mode,j,s=args
    return measure(V,mode,j,s)

def main(path):
    global V
    V,meta=stream(path)
    with ProcessPoolExecutor(max_workers=4) as ex:
        rows=list(ex.map(analyze,[(u,j,s) for u in range(2) for j in range(PHASE) for s in COUNTS]))
    win=max((r for r in rows if r['best']),key=lambda r:r['best']['score'],default=None)
    fixed=max((r['legacy_best']['legacy'] for r in rows if r['legacy_best']),default=None)
    thirds=[]
    if win:
        for part in np.array_split(V,3):
            thirds.append(measure(part,win['mode'],win['j'],win['arcs']))
    def passed(r):return bool(r and r['best'] and r['best']['score']>=CUT)
    return dict(meta=meta,n=len(V),cut=CUT,tests=TESTS,passed=passed(win),best=win,
                legacy=fixed,thirds_hits=sum(map(passed,thirds)),thirds=thirds,all_sensors=rows)

if __name__=='__main__':
    path,h=get_movie()
    a=main(path)
    save('movie.json',dict(sha256=h,**a))
    print({k:v for k,v in a.items() if k not in ('all_sensors','thirds')})
