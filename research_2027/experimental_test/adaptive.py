"""Post hoc: phase-pooled lower e bound, without any retuning of the detector."""
import sys,math,json
from pathlib import Path
from fractions import Fraction
import csv, numpy as np
import motor_audit as m
import frozen as f

# Include all original searches plus both published demonstration intervals.
M=(808+2)*2000001**2*200*2
CUT=math.log(M/.01)

def bound(counts,step):
    a,c,b=counts
    n=a+b+c
    if n==0 or c*c<=4*a*b:return 0.
    p=(2*b+c)/(2*n)
    mm=n/step
    emp=math.fsum(w*math.log((w/n)/v) for w,v in
      [(a,(1-p)**2),(c,2*p*(1-p)),(b,p*p)] if w)
    return emp/step-math.log((mm+1)*(mm+2)/2)

def summarize(x,y,full=False):
    center,s=m.label(x,y)
    z=int.from_bytes(np.packbits(s,bitorder='little'),'little')
    n=len(s)
    p=Fraction(z.bit_count(),n)
    values=[]
    if 0<p<1:
        for k in range(1,201):
            r=m.at_lag(z,n,k,p)
            if r is None:continue
            a=bound(r['T_counts'],k)
            b=bound(r['B_counts'],k+1)
            values.append(dict(k=k,T_mix=a,B_mix=b,mix=min(a,b),L=r['L'],
                               p=float(p),r1=r['r1'],r2=r['r2'],tv=r['tv']))
    best=max(values,key=lambda v:v['mix'],default=None)
    pre=max(values,key=lambda v:v['L'],default=None)
    return dict(eligible=len(values),best=best,original=pre,hit=bool(best and best['mix']>=CUT))

def run(data,out):
    xys=m.load_motor(Path(data)/'file2000res.npy.7z')
    ans=dict(M=M,cut=CUT)
    for key,(u,v,w) in [(i,xys[i]) for i in (20,29)]:
        i,j=(100000,1500000) if key==20 else (265000,len(u)-500000)
        whole=summarize(u,v)
        author=summarize(u[i:j],v[i:j])
        blocks=[]
        for h in range(0,len(u)-99999,100000):
            r=summarize(u[h:h+100000],v[h:h+100000])
            blocks.append(dict(t=h//10000,**r))
        ans[str(key)]=dict(whole=whole,author=author,blocks=blocks)
        print(key,'full/author',[(a['best']['k'],a['best']['mix']) for a in [whole,author]],
              'blocks',sum(x['hit'] for x in blocks))
    # Same brightness centroids and same discrete centers as in motors.py.
    import motors
    from unittest.mock import patch
    ans['video']=[]
    with patch.object(motors,'evaluate',summarize):
        for i in range(1,4):
            projections=motors.bead(Path(data)/('pybrat%d.avi'%i))
            ans['video'].append(projections)
            print('video',i,[(v['best'] or {}).get('mix') for v in projections])
    f.save(ans,Path(out)/'adaptive.json')

if __name__=='__main__':
    run(*(sys.argv[1:] or ['data','out']))
