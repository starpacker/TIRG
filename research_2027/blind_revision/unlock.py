"""Reveal labels only after remote deposit of the predictions. Score without tuning."""
import argparse,json,zlib,io
import numpy as np
from scipy.fft import rfft
from pathlib import Path
from sources import save,digest
from pack_trap import ROOT,N
from blind import LO,HI,FS
def truth(r):
    if not r['amp']:return None
    raw=zlib.decompress((ROOT/(str(r['offset'])+'.deflate')).read_bytes(),-15)
    assert digest(raw)==r['raw_sha']
    m=np.load(io.BytesIO(raw),allow_pickle=False)[:N,1].astype(float)
    assert len(m)==N and np.isfinite(m).all() and np.ptp(m)>0
    v=np.abs(rfft(m-m.mean()))
    left=(N+HI-1)//HI
    right=N//LO
    return int(v[left:right+1].argmax())+left

def reveal(rows,pred):
    results=[]
    lookup={r['bit_sha']:r for r in rows}
    assert sorted(lookup)==sorted(r['id'] for r in pred['results'])
    for p in pred['results']:
        r=lookup[p['id']]
        j=truth(r)
        err=(abs(N/p['period']/j-1) if j else None)
        ok=p['on'] and bool(j) and err<=.01
        ferr=abs(p['fft_bin']/j-1) if j else None
        results.append(dict(**r,ref_bin=j,predicted=p['on'],period=p['period'],error=err,
                            hit=ok,fft_hit=p['fft_on'] and bool(j) and ferr<=.01,
                            fft_predicted=p['fft_on'],log_e=p['log_e']))
    summary={}
    for amp in (0,10,1):
        z=[r for r in results if r['amp']==amp]
        summary[str(amp)]={'n':len(z),**{k:sum(r[k] for r in z) for k in ['predicted','hit','fft_predicted','fft_hit']}}
    return dict(summary=summary,results=results)

if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('series',choices=['first','repeat'])
    a=q.parse_args()
    labels=ROOT/(a.series+'.key')
    pred=Path(a.series+'_pred.json')
    r=reveal(json.loads(labels.read_bytes()),json.loads(pred.read_bytes()))
    r.update(key_sha=digest(labels.read_bytes()),prediction_sha=digest(pred.read_bytes()))
    save(a.series+'_outcome.json',r)
    print(r['summary'])
