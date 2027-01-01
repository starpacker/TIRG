"""Execute only after all channels' blind decisions have been committed."""
import numpy as np
import pandas as pd
from seal import check,LAB,TAB,cohort,mat,P,dump
from score_field import baseline,fetch
import zipfile, json
from audio_source import members

def references():
    check(TAB)
    check(LAB)
    names=cohort()
    q=pd.read_excel(TAB)
    q['Date']=q.Date.astype(str).str.extract(r'(20230928_\d{6})')
    tab=q[q.Date.isin(names)].sort_values('Date').reset_index(drop=True)
    assert tab.Date.tolist()==list(names)
    t=tab[['Inverter','RPM','Torque','Volts','Current','Speed']].astype(float)
    t['stamp']=tab.Date
    t['run']=tab.Date>='20230928_100911'
    t['acoustic']=''
    for f,g in t.groupby('Inverter'):
        a=g[g.run].index[::-1]
        for rank,i in enumerate(a,1):
            t.loc[i,'acoustic']=f'T0F{int(f):02}P{rank}-1'
        t.loc[g[~g.run].index,'acoustic']=f'TloT0F{int(f):02}-1'
    assert set(t.acoustic)=={a.filename.split('/')[-1][:-4] for p,a in members()}
    with zipfile.ZipFile(LAB) as z:
        for j,f in enumerate(names.values()):
            T,R=mat(z,f,['Torque','RPM'])
            t.loc[j,'mat_T']=T.mean()
            # 4 pulses per turn. DC and very slow drift excluded.
            F=abs(np.fft.rfft((R-R.mean())*np.hanning(len(R))))
            t.loc[j,'hallRPM']=(int(F[60:6000].argmax())+60)*.25
    t['shaft']=t.Torque*t.RPM*2*np.pi/60
    t['out']=-t.shaft
    t['VI']=t.Volts*t.Current
    return t

def restore(kind,t):
    z,idx,coin=fetch(kind)
    z['coin']=coin
    z=z.iloc[np.argsort(idx)].reset_index(drop=True)
    if kind=='sound':
        z.index=sorted(t.acoustic)
        z=z.loc[t.acoustic].reset_index(drop=True)
    return z

def groups(t,s,ids):
    p=[]
    for f,g in t[t.run].groupby('Inverter'):
        if len(g)<3:continue
        a=g.index
        v=s[a]
        i=min(a,key=lambda j:(abs(s[j]-.5*v.max()),ids[j]))
        r=min(a,key=lambda j:(-s[j],ids[j]))
        j=g.out.idxmax()
        def quality(k):
            return float(t.out[k]/g.out.max()) if g.out.max()>0 else 0.
        p.append(dict(f=int(f),n=len(a),best=str(t.stamp[j]),best_W=float(g.out.max()),
            pick=str(t.stamp[i]),physical_ratio=quality(i),fastest=str(t.stamp[r]),fast_ratio=quality(r),
            signed_maximum=float(g.shaft.max()),signed_pass=bool(g.shaft.max()>0 and t.shaft[i]>=.8*g.shaft.max()),
            ties=int(sum(abs(v-.5*v.max())==abs(s[i]-.5*v.max())))))
    return p

def channels(kind,t):
    z=restore(kind,t)
    on=t.run
    groups_all={}
    scores={}
    for c in ['raw','bit']:
        for key,s,gate in [('top',z[c+'_top']*6,np.ones(len(t),bool)),
                  ('L',z[c+'_line']*6,z[c+'_L']>=10),('tri',z[c+'_tri']*6,z[c+'_A']>=14),
                  ('harm',z.harm*6,z.harm_count>=3)]:
            if key=='harm' and c=='raw': continue
            name='comb' if key=='harm' else c+'_'+key
            ok=abs(s-t.RPM)<=.05*t.RPM
            r=dict(off_correct=int(sum(~on&~gate)),moves=int(sum(on&gate)),rpm_hits=int(sum(on&ok)),
                complete=int(sum(on&gate&ok)),hz_shift_minmax=[])
            for h in [-1,1]:
                u=t[on].groupby('Inverter').RPM.shift(h).reindex(t.index)
                v=(abs(s-u)<=.05*u)&gate
                r['hz_shift_minmax'].append([int(v.sum()),int(u.notna().sum())])
            scores[name]=r
            if key=='top':continue
            g=groups(t,s*gate,z.id)
            r['signed_power_hits']=sum(y['signed_pass'] for y in g)
            r['negative_convention_hits']=sum(y['physical_ratio']>=.8 for y in g)
            r['negative_fast_hits']=sum(y['fast_ratio']>=.8 for y in g)
            if name in ['bit_tri','bit_L','raw_L','comb']:groups_all[name]=g
    arrows={}
    for k in ['bit_arrow','raw_arrow','inc']:
        m=(z[k]*z.coin)[on]
        ok=int((m>0).sum())
        arrows[k]=dict(correct=ok,ties=int((m==0).sum()),log10_fair_baseline=baseline(len(m),ok))
    a=scores['bit_tri']
    return dict(scores=scores,arrows=arrows,groups=groups_all,pass_switch=bool(a['off_correct']>=.85*sum(~on) and a['complete']>=.6*sum(on)),
      beat_line=a['complete']>scores['bit_L']['complete'],pass_arrow=bool(arrows['bit_arrow']['correct']>=.7*sum(on)
         and arrows['bit_arrow']['log10_fair_baseline']<=-2),pass_power=a['signed_power_hits']>=.6*len(groups_all['bit_tri']))

def analyse():
    t=references()
    e=restore('electric',t)
    on=t.run
    out=dict(run=int(on.sum()),stopped=int((~on).sum()),max_T_error=float(abs(t.Torque-t.mat_T).max()),
        hall_agree=int((abs(t.hallRPM[on]-t.RPM[on])<=.05*t.RPM[on]).sum()),
        negative_T=int(sum(on&(t.Torque<0))),electric_on=int(sum(on&(e.on==1))),electric_off=int(sum((~on)&(e.on==0))),
        electric_groups=[],inversions=0)
    for f,g in t[on].groupby('Inverter'):
        out['inversions']+=int(sum(np.diff(g.RPM)>0))
        i=min(g.index,key=lambda j:(-e.VI[j],e.id[j]))
        r=float(t.out[i]/g.out.max()) if g.out.max()>0 else 0.
        out['electric_groups'].append(dict(f=int(f),stamp=t.stamp[i],W=float(t.out[i]),ratio=r,
            signed_pass=bool(g.shaft.max()>0 and t.shaft[i]>=.8*g.shaft.max())))
    out['electric_signed']=sum(i['signed_pass'] for i in out['electric_groups'])
    out['electric_negative']=sum(i['ratio']>=.8 for i in out['electric_groups'])
    for key in ['sound','pitot']:out[key]=channels(key,t)
    t.to_csv(P/'reference.csv',index=False)
    dump('lab_result.json',out)
if __name__=='__main__':analyse()
