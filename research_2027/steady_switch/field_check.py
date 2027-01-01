"""Stream positions and control diagnostics. No window identities from the blinding map disclosed."""
import numpy as np
import pandas as pd
import json
from seal import FIELD, P, dump
from score_field import summary

def audit():
    cols=['Time','B1Pos','XTurbSpeed1','TurbSpeed2','RST2','DCC','DCV','GenTorqSP','DCCREF','PwrPercent','WSN']
    R=pd.read_csv(FIELD,usecols=cols)
    Z=pd.read_csv(P/'field_scores.csv')
    on=Z[Z.group=='ON'].sort_values('start')
    A=on.start.to_numpy()[:,None]+np.arange(1200)
    u=R.B1Pos.to_numpy()[A]
    t=R.Time.to_numpy()[A]
    d=(np.diff(u)+180)%360-180
    speed=d*1200/360
    b=R.XTurbSpeed1.to_numpy()[A]
    rpm2=R.TurbSpeed2.to_numpy()[A]
    mis=speed-b[:,:-1]
    test=dict(timing_quantiles=summary(np.diff(t)),quantiles_deg=summary(d),
        pct_integer=float(np.mean(abs(u-np.rint(u))<1e-5)),
        pct_zero_step=float(np.mean(d==0)),min_step=summary(speed.min(axis=1)),
        max_step=summary(speed.max(axis=1)),max_abs_mismatch=summary(abs(mis).max(axis=1)),
        smooth={},rpm2_vs_rpm1=summary(rpm2.mean(axis=1)-b.mean(axis=1)),n=len(on))
    for n in (1,2,4,10,20):
        z=np.c_[np.zeros(len(on)),np.cumsum(speed,axis=1)]
        v=(z[:,n:]-z[:,:-n])/n
        test['smooth'][n]=dict(positive=int((v.min(axis=1)>0).sum()),
          band=int(((v.min(axis=1)>=6)&(v.max(axis=1)<=102)&(v.max(axis=1)<=1.5*v.min(axis=1))).sum()))
    test['enclosed_and_absband']=int((on.absband*on.contained).sum())
    test['exclude_and_absband']=int((on.absband*on.exclude).sum())
    matches=json.load(open('comparison.json'))
    ids=[q['start'] for m in matches.values() for q in m.get('rows',[])]+Z.start[Z.risk==1].tolist()
    detail={}
    for i in sorted(set(ids)):
        q=R.iloc[i:i+1200]
        detail[int(i)]=dict(day=str(pd.Timestamp('1904-01-01')+pd.to_timedelta(q.Time.iloc[0],unit='s')),
          mean={k:round(float(v),6) for k,v in q.mean().items() if np.isfinite(v)},
          sd={k:round(float(v),6) for k,v in q.std().items() if np.isfinite(v)},
          power_deciles=summary((q.DCC*q.DCV).to_numpy().reshape(12,100).mean(axis=1)),
          torque_deciles=summary(q.RST2.to_numpy().reshape(12,100).mean(axis=1)))
    dump('field_audit.json',dict(steps=test,windows=detail))
if __name__=='__main__':audit()
