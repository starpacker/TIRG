"""Evaluate locked direction and entropy predictions per whole film."""
import csv
import sys
import numpy as np
from movie_driver import schedule
from ring_truth import run,PARAMS

def evaluate(masked,key,output):
    tasks=schedule(key)
    ref={k:run(p)['rows']['9']['s'] for k,p in PARAMS.items()}
    with open(masked,encoding='utf-8') as f:
        records=list(csv.DictReader(f))
    assert len(records)==32==len(tasks)
    data=[]
    for i,((k,t,s),line) in enumerate(zip(tasks,records)):
        r={f:float(z) for f,z in line.items()}
        assert int(r["id"])==i+1
        assert np.all(np.isfinite(list(r.values())))
        hit=lambda v:int((1 if v>=0 else -1)==t)
        data.append(dict(id=i+1,group=k,T=t,S=s,target=ref[k],
                         old=r['s64'],new=r['ratio64'],old32=r['s32'],new32=r['ratio32'],
                         oldflag=int(r['flag64']),newflag=int(r['bad64']),
                         old32flag=int(r['flag32']),new32flag=int(r['bad32']),
                         hidden=hit(r['early64']),shown=hit(s*r['early64']),
                         full=hit(s*r['all64']),imag=hit(s*r['imag64']),
                         coarse=hit(s*r['early32']),duration=r['duration'],
                         signed_b=s*r['imag64'],reversal=r['reversal_error']))
    with open(output,"w",encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
    def report(name,subset):
        col=lambda k:np.array([item[k] for item in subset])
        target=col("target")
        active=np.all(target>0)
        assert active or np.all(target==0)
        unit=target if active else 1
        rms=lambda a:np.sqrt((a*a).mean())
        v=[name,len(subset)]
        for method in ['old','new']:
            err=(col(method)-target)/unit
            delta=(col(method)-col(method+'32'))/unit
            v.extend([f"{err.mean():+.6f}",f"{rms(err):.6f}",
                      int(sum(abs(err)<=.1)) if active else '-',
                      int(sum(col(method+'flag')>0)),int(sum(col(method+'flag')%2)),
                      f"{rms(delta):.6f}"])
        print(*v,*[sum(col(k)) for k in ("hidden","shown","full","imag","coarse")])
    print("class n oldbias oldrms in10 bad fail step newbias newrms in10 bad fail step hidden shown full imag coarse")
    for k in 'ABCD':
        report(k,[r for r in data if r['group']==k])
    active=[r for r in data if r['target']>0]
    report("driven",active)
    for t in (1,-1):
        report("T"+str(t),[r for r in active if r['T']==t])
    print("maximum reversal residual",max(row['reversal'] for row in data))
    print("mean physical time",np.mean([r['duration'] for r in data]))
    print("coarse flags old new",*[sum(r[m+'32flag']>0 for r in data) for m in ('old','new')])
    return data

if __name__=="__main__":
    evaluate(*sys.argv[1:])
