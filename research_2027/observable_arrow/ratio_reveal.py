"""Compare the locked new estimator and the old one on exactly the same masked batches."""
import csv
from pathlib import Path
import sys
import numpy as np
from ring_driver import RATIO_DIGEST,PARAMS,schedule
from ring_truth import run,PARAMS as TRUTH

def evaluate(scores,key,output):
    assert TRUTH==PARAMS
    tasks=schedule(key,RATIO_DIGEST)
    truth={k:run(p)['rows'] for k,p in TRUTH.items()}
    with open(scores,encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(tasks)==66
    ready=[]
    for idx,((k,n,t,s),row) in enumerate(zip(tasks,rows)):
        assert int(row['id'])==idx+1
        r={key:float(v) for key,v in row.items()}
        assert np.isfinite(list(r.values())).all()
        hit=lambda x: int((1 if x>=0 else -1)==t)
        ready.append(dict(id=idx+1,group=k,N=n,T=t,S=s,target=truth[k][str(n)]['s'],
            new=r['ratio64'],old=r['s64'],new32=r['ratio32'],old32=r['s32'],
            newflag=int(r['bad64']),oldflag=int(r['flag64']),
            new32flag=int(r['bad32']),old32flag=int(r['flag32']),
            den=r['den64'],D=r['D64'],J=r['J64'],signed_b=s*r['imag64'],
            hidden=hit(r['early64']),shown=hit(s*r['early64']),long=hit(s*r['all64']),
            ratio_hidden=hit(r['imag64']),ratio_shown=hit(s*r['imag64'])))
    with Path(output).open("w",encoding="utf-8",newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(ready[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(ready)
    def report(name,items):
        col=lambda k:np.array([r[k] for r in items])
        gt=col("target")
        active=gt[0]>0
        assert ((gt>0)==active).all()
        scale=gt if active else 1.
        rms=lambda w:np.sqrt(np.mean(w*w))
        win=np.sum(abs(col('new')-gt)<abs(col('old')-gt))
        parts=[f"{name:6}",len(items)]
        for method in ['old','new']:
            err=(col(method)-gt)/scale
            diff=(col(method)-col(method+'32'))/scale
            parts.extend([f"{err.mean():+.6f}",f"{rms(err):.6f}",
                          np.sum(abs(err)<=.1) if active else '-',
                          np.sum(col(method+'flag')>0),np.sum(col(method+'flag')%2),
                          f"{rms(diff):.6f}"])
        print(*parts,win,*[col(k).sum() for k in ('hidden','shown','long','ratio_hidden','ratio_shown')])
    print("cell n oldbias oldrms in10 bad fail step newbias newrms in10 bad fail step wins hidden shown long rawratio calibratedratio")
    for k in 'ABCD':
        case=[r for r in ready if r['group']==k]
        for n in sorted({r['N'] for r in case}):
            report(f"{k}{n}",[r for r in case if r['N']==n])
        if k!='D':
            report(k,case)
    active=[r for r in ready if r['group']!='D']
    report("drive",active)
    for side in (1,-1):
        report(f"T{side}",[r for r in active if r['T']==side])
    print("minimum absolute denominator",min(r['den'] for r in ready))
    print("coarse flags old new",*[sum(r[m+'32flag']>0 for r in ready) for m in ('old','new')])
    print("zero drive absolute means old new",*[np.mean([abs(r[m]) for r in ready if r['group']=='D']) for m in ('old','new')])
    return ready

if __name__=="__main__":
    evaluate(*sys.argv[1:])
