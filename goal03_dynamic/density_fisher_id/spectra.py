"""Reuse the 7959-constraint quadratics, with exactly zero source outside ranks 1..6."""
from pathlib import Path
import sys,runpy
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_hist_scale'))
from spectral import *
def arr(tmp,u,c,t):
    p=tmp/(c+t+'.gz')
    a,b,d=gzip.decompress(p.read_bytes()).split(b'\n',2)
    f=np.frombuffer(d,'<i8').reshape(299369,2).copy()
    assert np.min(f[:,1])>=0 and u in (1,-1)
    f[:,0]*=u
    return u*F(a.decode())+F(b.decode()),0,0,f
def propose(work,band,tmp):
    offer=system(work,band)(param(301))
    for u,dest in [(1,'upper'),(-1,'lower')]:
        target=here/dest
        target.mkdir(exist_ok=True)
        for c,t in records():
            center,_,_,f=arr(tmp,u,c,t)
            x,v=offer(center,f[:,0]/FG,0)
            print(dest,c,t,u*x,flush=True)
            with (target/('301'+c+t+'.gz')).open('xb')as a:a.write(gzip.compress(v.tobytes(),mtime=0))
def certify(work,band,tmp):
    assert json.loads(gzip.decompress((work/'polar.json.gz').read_bytes()))==read('density_hist_scale/polar')
    check=runpy.run_path(str(site/'check.py'))['verify']
    cert={}
    for u,dest in [(1,'upper'),(-1,'lower')]:
        check.__globals__.update(target=lambda w,c,t:arr(tmp,u,c,t),
                tails=lambda w,c,t:([],{},[]),outside=lambda c,clip:{7:F()})
        out=check(work,band,here/dest,301)
        for c,t in records():
            row=out[c][t]
            row['signed_second_upper']=row.pop('actual_fourth')
        cert[dest]=out
    p=here/'squares.json'
    if p.exists():assert json.loads(p.read_bytes())==json.loads(json.dumps(cert))
    else:
        with p.open('x')as a:json.dump(cert,a,indent=1);a.write('\n')
if __name__=='__main__':
    work,band,tmp=map(Path,sys.argv[1:4])
    (propose if '--propose'in sys.argv else certify)(work,band,tmp)
