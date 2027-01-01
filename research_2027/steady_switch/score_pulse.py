"""Read external power / torque columns only after the two prediction commits."""
import pandas as pd
import numpy as np
import json,zipfile
from seal import P,dump,digest,mat
from pulse_source import cohort,S1TAB
from pulse import read,rpm4,events,current_fit
from score_field import fetch,summary
from clock_inputs import runs

def load(kind):
    z,idx,sign=fetch(kind)
    assert digest(P/kind/'amps.npy')==json.load(open(kind+'_commit.json'))['sha256_amps']
    z['sign']=sign
    z=z.iloc[np.argsort(idx)].reset_index(drop=True)
    src,names=cohort(kind)
    if kind=='early':
        assert digest(S1TAB,'md5')=='58b08fe385d98eb8c87f5c6ae0baeeba'
        q=pd.read_excel(S1TAB)
        q['stamp']=q.Date.astype(str).str.extract(r'(\d{8}_\d{6})')
        q=q[q.stamp.notna()].copy()
        assert len(set(q.stamp))==len(q)
    else:q=runs(power=True)
    miss=sorted(set(names)-set(q.stamp))
    extras=sorted(set(q.stamp)-set(names))
    z['stamp']=list(names)
    y=z.merge(q,on='stamp',how='inner').sort_values('stamp').reset_index(drop=True)
    for c in ['Volts','Torque','RPM','Inverter','Current']:y[c]=y[c].astype(float)
    with zipfile.ZipFile(src) as arc:
        for j,g in y.iterrows():
            v,T=mat(arc,names[g.stamp],['RPM','Torque'])
            v=v[:120000]
            b=v<2.5
            prop=read(b)
            rev=read(b[::-1])
            obs=prop if g.sign==1 else rev
            assert obs['N']==g.N and obs['direction']==g.direction
            y.loc[j,'reverse_correct']=(rev['direction']<0)
            y.loc[j,'positive_correct']=(prop['direction']>0)
            y.loc[j,'rawW']=rpm4(v)
            y.loc[j,'mat_T']=T.mean()
            h=np.diff(events(b))*g.RPM/120000
            y.loc[j,'short']=np.mean((h>=.125)&(h<.375)) if len(h) else 0
            y.loc[j,'long']=np.mean((h>=.375)&(h<.625)) if len(h) else 0
            y.loc[j,'duty']=b.mean()
            y.loc[j,'P4']=current_fit(g.N/4,g.Current)['What']
    y['P']=-y.Torque*y.RPM*2*np.pi/60
    y.to_csv(P/(kind+'_scores.csv'),index=False)
    return y,miss,extras

def analyse(kind):
    y,miss,extras=load(kind)
    q=y[y.RPM>=30].copy()
    n=len(q)
    Pgood=q[q.P>=5].copy()
    low=q[q.P<5]
    def hit(x):
        return int(sum(abs(x/q.RPM-1)<=.05))
    groups=[]
    for f,g in q.groupby('Inverter'):
        if len(g)<4:continue
        i=g.What.idxmax()
        j=g.P4.idxmax()
        k=g.P.idxmax()
        groups.append(dict(f=float(f),n=len(g),best=g.stamp[k],pick=g.stamp[i],best_W=float(g.P[k]),
             ratio=float(g.P[i]/g.P[k]) if g.P[k]>0 else 0.,
             using_N4_ratio=float(g.P[j]/g.P[k]) if g.P[k]>0 else 0.))
    y3=hit(q.N/3)
    gap=int(sum(q.short.between(.6,.72)&q.long.between(.28,.39)))
    arrow=int(sum(q.direction*q.sign>0))
    both=int(sum(q.positive_correct&q.reverse_correct))
    wrong=int(sum(q.N/4<.85*q.RPM))
    vol=abs(q.Vhat-q.Volts)
    tor=abs(q.That-abs(q.Torque))
    d=abs(Pgood.What/Pgood.P-1)
    p_hits=int(sum(d<=.15))
    pick=sum(g['ratio']>=.9 for g in groups)
    rs=dict(n_all=len(y),unmatched_mat=miss,unmatched_table=extras,n=n,dates=sorted(set(q.stamp.str[:8])),
      count3_hits=y3,count4_hits=hit(q.N/4),raw_welch=hit(q.rawW),bit_welch=hit(q.welch),
      count4_low=wrong,arrow=arrow,both_directions=both,spacing=gap,pulses_per_rev=summary(q.N/q.RPM),
      duty=summary(q.duty),short=summary(q.short),long=summary(q.long),
      raw_torque_absdiff=summary(abs(q.Torque-q.mat_T)),
      torque_error=summary(tor),voltage_error=summary(vol),power_n=len(d),power_hits=p_hits,
      power_error=summary(d),wrong_power_error=summary(abs(Pgood.P4/Pgood.P-1)),
      low_power_n=len(low),low_power_error_W=summary(abs(low.What-low.P)),groups=groups,pick_ok=pick,
      pick_N4=sum(g['using_N4_ratio']>=.9 for g in groups),
      pulse_pass=bool(n>=20 and y3>=.9*n and arrow>=.85*n and gap>=.8*n and wrong>=.8*n),
      energy_pass=bool(n>=20 and vol.median()<=2 and tor.median()<=.04 and len(d) and p_hits>=.8*len(d)),
      pick_pass=bool(n>=20 and len(groups) and pick>=.75*len(groups)))
    dump(kind+'_result.json',rs)
    return rs

if __name__=='__main__':
    for kind in ['pulse','early']:analyse(kind)
