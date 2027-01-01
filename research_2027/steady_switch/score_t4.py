"""Use only after publication of both blind T4 prediction packets."""
import numpy as np, pandas as pd
import json,zipfile
from pathlib import Path
from seal import LAB, P, digest, dump, mat
from score_field import fetch,baseline
from clock_inputs import runs,mapping
from t4 import files
from score_t8 import report
from scipy.optimize import linear_sum_assignment

def signals():
    z,idx,coin=fetch('t4')
    z['coin']=coin
    z=z.iloc[np.argsort(idx)].reset_index(drop=True)
    z['name']=list(files())
    z['f']=z.name.str.extract(r'F([0-9]+)').astype(int)
    z['p']=z.name.str.extract(r'P([0-9]+)').fillna('0').astype(int)
    z['U']=z.f.map({12:6.,16:8.1,24:12.3,28:14.4})
    t=runs(power=True)
    t['shaft']=-t.Torque*t.RPM*np.pi/30
    t['elec']=t.Volts*t.Current
    with zipfile.ZipFile(LAB) as a:
        for i,row in t.iterrows():
            v,T=mat(a,row.stamp+'.mat',['RPM','Torque'])
            assert abs(T.mean()-row.Torque)<1e-5
            s=np.abs(np.fft.rfft((v-v.mean())*np.hanning(len(v))))**2
            for m in [1,2,4]:
                j=row.RPM*m
                r=max(10,round(.03*j))
                t.loc[i,'hall'+str(m)]=s[max(1,int(j-r)):int(j+r+1)].sum()/s[1:].sum()
    y=z.merge(t,on=['p','f'],how='left',validate='one_to_one').sort_values(['f','p']).reset_index(drop=True)
    assert len(y)==36 and y.RPM.notna().sum()==32
    return y

def switches(y):
    out=report(y)
    d=out['bit_tri']
    out['order_pass']=d['asc']>=22 and d['asc']-d['desc']>=13 and d['wins']>=3
    a=out['bit_tri_bounded']
    out['switch_pass']=a['off']>=3 and a['complete']>=21
    out['arrow_pass']=out['bit_arrow']['hits']>=23 and out['bit_arrow']['log10_fair']<=-2
    out['power_pass']=out['power_hits']['tri']>=3 and out['speed_gains']>=3 and all(g['median_T']<0 for g in out['groups'])
    return out

def clock(y):
    out={}
    info=json.loads(Path('clock_commit.json').read_text())
    assert digest(P/'clock_keys.json')==info['sha256_secret']
    assert digest(P/'clock'/'input.npz')==info['sha256_inputs']
    z=json.loads(Path('clock_pred.json').read_text())
    ii,jj,coin=mapping()
    for k,name in enumerate(['tri','linear']):
        a=[]
        for index,(f,g) in enumerate(y[y.p>0].groupby('f')):
            q=z[index][k]
            M=np.array(q['score'])
            co=coin[index]
            p=ii[index]
            h=jj[index]
            row=np.arange(8)
            asc=h.argsort()[p]
            desc=h.argsort()[7-p]
            best=M[:,:,:2].max(2)
            subset=M[row,asc,:]
            hit=np.sign(subset[:,0]-subset[:,1])*co>0
            peak=subset[:,:2].max(1)
            lag=subset[:,2]
            order=best[row,asc]
            other=best[row,desc]
            signed=co*(subset[:,0]-subset[:,1])
            a.append(dict(f=int(f),correct=int(sum(hit)),strong=int(sum(hit&(peak>=.4))),
                direct=int(sum(q['raw']==asc)),assignment=int(sum(q['match']==asc)),
                asc_sum=float(sum(order)),desc_sum=float(sum(other)),
                better=bool(sum(order)>sum(other)),peak_median=float(np.median(peak)),
                margin_median=float(np.median(signed)),
                seconds_hit=sorted((lag[hit]/10).tolist())))
        tot={key:sum(r[key] for r in a) for key in ['correct','strong','direct','assignment','better']}
        tot['groups']=a
        tot['log10_key_only_baseline']=baseline(32,tot['correct'])
        out[name]=tot
    d=out['tri']
    out['pass']=bool(d['better']>=3 and d['correct']>=24 and d['strong']>=18)
    out['beat_linear']=bool(d['correct']>out['linear']['correct'])
    out['spectrum']={}
    for key in ['bit_line','bit_tri','raw_line']:
        direct=assigned=0
        for f,g in y[y.p>0].groupby('f'):
            # random display order used only to break exact ties
            g=g.sort_values('id')
            # Reference is always chronological, even if RPM ordering fails.
            diff=abs(g[key].to_numpy()[:,None]*6-g.sort_values('p').RPM.to_numpy()[None,:])
            truth=g.p.to_numpy()-1
            direct+=int(sum(diff.argmin(1)==truth))
            assigned+=int(sum(linear_sum_assignment(diff)[1]==truth))
        out['spectrum'][key]=dict(direct=direct,assignment=assigned)
    return out

if __name__=='__main__':
    y=signals()
    y.to_csv(P/'t4_scores.csv',index=False)
    dump('t4_result.json',switches(y))
    dump('clock_result.json',clock(y))
