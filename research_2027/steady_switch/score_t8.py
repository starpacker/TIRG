"""Preregistered order and load comparisons. No use of speed to assign labels."""
from score_field import fetch,baseline
from seal import TAB,LAB,P,mat,check,dump
import pandas as pd
import numpy as np
from t8 import files
from itertools import product
import zipfile, re

def inputs():
    check(LAB)
    check(TAB)
    z,idx,coin=fetch('t8')
    z['coin']=coin
    z=z.iloc[np.argsort(idx)].reset_index(drop=True)
    z['name']=list(files())
    z['f']=z.name.str.extract(r'F([0-9]+)').astype(int)
    z['p']=z.name.str.extract(r'P([0-9]+)').fillna('0').astype(int)
    z['U']=z.f.map({12:6.,16:8.1,20:10.2,24:12.3,28:14.4})
    q=pd.read_excel(TAB)
    q['stamp']=q.Date.astype(str).str.extract(r'(\d{8}_\d{6})')
    t=q[q.stamp.between('20230927_093855','20230927_111858')].copy()
    for k in ['RPM','Inverter','Torque','Volts','Speed','Current']:t[k]=t[k].astype(float)
    t=t.sort_values(['Inverter','stamp'])
    assert t.groupby('Inverter').size().tolist()==[8]*5
    t['f']=np.repeat([12,16,20,24,28],8)
    t['p']=np.tile(np.arange(1,9),5)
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
    assert len(y)==45 and y.RPM.notna().sum()==40
    return y

def report(y):
    moving=y.p>0
    out={}
    t=y[moving].reset_index(drop=True).copy()
    def counters(s):
        h=t.groupby('f').RPM.transform(lambda a:a.to_numpy()[::-1])
        forward=abs(s-t.RPM)<=.05*t.RPM
        back=abs(s-h)<=.05*h
        mat=[(int(forward[x.index].sum()),int(back[x.index].sum())) for _,x in t.groupby('f')]
        near={}
        for step in [1,-1]:
            u=t.groupby('f').RPM.shift(step)
            near[step]=int((abs(s-u)<=.05*u).sum())
        totals=sorted(map(sum,product(*mat)))
        return dict(asc=int(sum(forward)),desc=int(sum(back)),by_f=mat,near=near,all_orders=totals,
             wins=sum(a>b for a,b in mat))
    for key in ['bit_tri','bit_line','raw_tri','raw_line','bit_top','raw_top']:
        out[key]=counters(t[key]*6)
    q=out['bit_tri']
    out['order_pass']=q['asc']>=28 and q['asc']-q['desc']>=16 and q['wins']>=4
    for key in ['bit','raw']:
        for algo,gate,cut in [('tri','A',14),('line','L',10)]:
            s=y[key+'_'+algo]
            lam=np.pi*.125*.2*s/y.U
            plain=y[key+'_'+gate]>=cut
            within=abs(s*6-y.RPM)<=.05*y.RPM
            for name,ok in [('old',plain),('bounded',plain&lam.between(.15,1.75))]:
                out[key+'_'+algo+'_'+name]=dict(off=int(sum(~moving&~ok)),on=int(sum(moving&ok)),
                  complete=int(sum(moving&within&ok)))
    a=out['bit_tri_bounded']
    out['switch_pass']=a['off']>=4 and a['complete']>=26
    out['beat_spectrum']=a['complete']>out['bit_line_bounded']['complete']
    for key in ['bit_arrow','raw_arrow','inc']:
        hit=int(sum(t[key]*t.coin==1))
        out[key]=dict(hits=hit,log10_fair=baseline(len(t),hit))
    out['arrow_pass']=out['bit_arrow']['hits']>=28 and out['bit_arrow']['log10_fair']<=-2
    m=[]
    for f,g in t.groupby('f'):
        g=g.sort_values('name').reset_index(drop=True)
        assert g.p.tolist()==list(range(1,9))
        lam=np.pi*.125*.2*g.bit_tri/g.U
        def choose(x):return int((x-.8).abs().idxmin())
        winner=choose(lam)
        peak=g.shaft.max()
        assert peak>0
        i=int(g.bit_tri.idxmax())
        q=int((g.bit_tri-.5*g.bit_tri.max()).abs().idxmin())
        trial={'tri':winner,'fastest':i,'half':q,'fixed4':3,'best':int(g.shaft.idxmax()),
               'spectrum':choose(np.pi*.125*.2*g.bit_line/g.U),'desc':7-winner}
        m.append(dict(f=int(f),max_W=float(peak),median_T=float(g.Torque.median()),
              first_last_voltage=[float(g.Volts[0]),float(g.Volts[7])],
              first_last_RPM=[float(g.RPM[0]),float(g.RPM[7])],
              signal_rank_corr=float(g.bit_tri.corr(g.Volts,method='spearman')),
              powerpoints={k:dict(p=i+1,W=float(g.shaft[i]),ratio=float(g.shaft[i]/peak),electric=float(g.elec[i])) for k,i in trial.items()}))
    out['groups']=m
    out['ok_electrical']=int((t.elec>0).sum())
    out['negative_torque']=int((t.Torque<0).sum())
    out['hall_median_fractions']={str(j):float(t['hall'+str(j)].median()) for j in [1,2,4]}
    out['hall_fraction_gt_point1']=int((t[['hall1','hall2','hall4']].max(axis=1)>.1).sum())
    rel=pd.DataFrame([{k:v['ratio'] for k,v in x['powerpoints'].items()} for x in m])
    out['power_hits']={k:int(sum(v>=.8)) for k,v in rel.items()}
    out['speed_gains']=int(sum(rel.tri-rel.fastest>.2))
    out['attribution_flips']=int(sum((rel.tri>=.8)&(rel.desc<.8)))
    out['power_pass']=out['power_hits']['tri']>=4 and out['speed_gains']>=3 and all(g['median_T']<0 for g in m)
    out['change_pass']=out['attribution_flips']>=2
    return out

if __name__=='__main__':
    y=inputs()
    y.to_csv(P/'t8_scores.csv',index=False)
    dump('t8_result.json',report(y))
