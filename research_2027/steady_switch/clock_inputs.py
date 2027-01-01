"""14b, separate time reversal and permutations from normal acquisition."""
import pandas as pd
import numpy as np
from seal import order, P, D, digest, mat, check, LAB, TAB, dump
import zipfile,random,hashlib,json
from pathlib import Path

def runs(power=False):
    cols=['Date','Inverter','RPM']+(['Torque','Volts','Current','Speed'] if power else [])
    q=pd.read_excel(TAB,usecols=cols)
    q['stamp']=q.Date.astype(str).str.extract(r'(\d{8}_\d{6})')
    t=q[q.stamp.between('20230927_152547','20230928_093941')].copy()
    for k in cols[1:]:t[k]=t[k].astype(float)
    groups=[g.sort_values('stamp').copy() for _,g in t.groupby('Inverter') if len(g)==8]
    assert len(groups)==4
    for f,g in zip([12,16,24,28],groups):
        g['f']=f
        g['p']=np.arange(1,9)
    return pd.concat(groups,ignore_index=True)

def mapping():
    _,coins=order('clock',32)
    rng=random.Random(int(json.loads((P/'clock_keys.json').read_text())['shuffle'],16))
    perm=np.stack([rng.sample(range(8),8) for _ in range(8)]).reshape(2,4,8)
    return *perm,coins.reshape(4,8)

def prepare():
    check(TAB)
    check(LAB)
    t=runs()
    ii,jj,coin=mapping()
    a=[]
    r=[]
    v=[]
    with zipfile.ZipFile(LAB) as source:
        for index,(f,g) in enumerate(t.groupby('f')):
            names=[f'T4F{f}P{p}-1.npy' for p in range(1,9)]
            x=np.stack([np.load(D/names[j])[::coin[index,k]] for k,j in enumerate(ii[index])])
            m=g.iloc[jj[index]]
            h=np.stack([mat(source,date+'.mat',['RPM'])[0] for date in m.stamp])
            assert np.isfinite(h).all() and h.shape==x.shape==(8,120000)
            a.append(x)
            r.append(h)
            v.append(m.RPM.to_numpy())
    d=P/'clock'
    d.mkdir(exist_ok=True)
    np.savez(d/'input.npz',a=a,r=r,rpm=v)
    dump('clock_commit.json',dict(sha256_secret=digest(P/'clock_keys.json'),
          sha256_inputs=digest(d/'input.npz'),n=32))
if __name__=='__main__':prepare()
