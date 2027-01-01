"""Unseal only after the complete observer file is committed. Uses no simulation."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from ring_driver import schedule,PARAMS
from ring_truth import run,PARAMS as TRUTH

BASE=Path(__file__).resolve().parent

def evaluate(scores,key,outputs=None):
    tasks=schedule(key)
    assert TRUTH==PARAMS
    table={k:run(p)['rows'] for k,p in TRUTH.items()}
    with open(scores,encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(tasks)==66
    results=[]
    for j,((k,n,t,s),row) in enumerate(zip(tasks,rows)):
        assert int(row['id'])==j+1
        target=table[k][str(n)]['s']
        w={name:float(v) for name,v in row.items()}
        assert np.isfinite(list(w.values())).all()
        sign=lambda x: 1 if x>=0 else -1
        signed=lambda x: int(sign(x*s)==t)
        results.append(dict(id=j+1,group=k,N=n,T=t,S=s,target=target,
                            s=w['s64'],flag=int(w['flag64']),coarse=w['s32'],
                            coarse_flag=int(w['flag32']),early=w['early64'],full=w['all64'],
                            hidden=int(sign(w['early64'])==t),shown=signed(w['early64']),
                            long_shown=signed(w['all64']),coarse_shown=signed(w['early32']),
                            ordered_drift=w['ordered_drift']))
    if outputs:
        with open(outputs,'w',encoding='utf-8',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(results[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(results)
    def report(name,r):
        col=lambda key:np.array([i[key] for i in r])
        truth=col('target')
        driven=truth[0]>0
        assert ((truth>0)==driven).all()
        scale=truth if driven else 1.
        err=(col('s')-truth)/scale
        coarse=(col('coarse')-col('s'))/scale
        rms=lambda x:np.sqrt(np.mean(x**2))
        num=lambda key:sum(col(key))
        n=len(r)
        print(f"{name:7} {n:2} {err.mean():+.5f} {rms(err):.5f} "
              f"{str(sum(abs(err)<=.1)) if driven else '-':>3} "
              f"{sum(col('flag')>0):2} {sum(col('flag')%2):2} "
              f"{num('hidden'):2} {num('shown'):2} {num('long_shown'):2} "
              f"{num('coarse_shown'):2} {rms(coarse):.6f} {col('s').mean():.5f}")
    print("case n bias rms within10 bad fail hidden shown long coarse paired_rms mean")
    active=[r for r in results if r["group"]!="D"]
    for k in 'ABCD':
        group=[r for r in results if r['group']==k]
        for n in sorted(set(r['N'] for r in group)):
            report(f"{k}{n}",[r for r in group if r['N']==n])
        if k!='D':
            report(k,group)
    report("drive",active)
    for t in [1,-1]:
        report("T"+str(t),[r for r in active if r['T']==t])
    nul=[r for r in results if r['group']=='D']
    print("D absolute mean |s|",np.mean([abs(r['s']) for r in nul]))
    print("D mean signed score",np.mean([r['early']*r['S'] for r in nul]))
    print("min positive-oriented margin in driven cells",
          min(r['early']*r['T']*r['S'] for r in active))
    print("ordered drift * T all",np.mean([r['ordered_drift']*r['T'] for r in results]))
    print("driven nonphysical ids",[r["id"] for r in active if r['flag']])
    print("coarse all failure count",sum(r['coarse_flag']%2 for r in results))
    return results

if __name__=='__main__':
    evaluate(*sys.argv[1:])
