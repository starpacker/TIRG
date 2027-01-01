"""Reveal only after field_pred, field_band and the key commitment are remote."""
from seal import P,FIELD,order,digest,dump,check
import math, json
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from band import work

def baseline(n,k):
    if not n:return None
    upper=sum(math.comb(n,i) for i in range(k,n+1))
    return round(math.log10(upper)-n*math.log10(2),8)

def summary(x):
    a=np.asarray(x,dtype=float)
    a=a[np.isfinite(a)]
    if a.size:return np.quantile(a,[0,.1,.5,.9,1]).round(5).tolist()

def fetch(kind):
    meta=json.loads(Path(kind+'_commit.json').read_text())
    assert digest(P/(kind+'_keys.json'))==meta['sha256_secret']
    assert digest(P/kind/'input.npy')==meta['sha256_inputs']
    idx,coin=order(kind,meta['n'])
    df=pd.read_csv(kind+'_pred.csv')
    assert np.array_equal(df.id,np.arange(len(idx)))
    return df,idx,coin

def assess():
    pred,idx,coin=fetch('field')
    R=pd.read_csv('field_band.csv')
    assert np.array_equal(pred.id,R.id)
    check(FIELD)
    starts=np.load(P/'field_starts.npy')[idx]
    cols=['Time','B1Pos','SysMode','DCC','DCV','XTurbSpeed1','RST2']
    ref=pd.read_csv(FIELD,usecols=cols)
    B=np.unpackbits(np.load(P/'field'/'input.npy')[:,0],axis=1)
    out=[]
    for j,i in enumerate(starts):
        t,u,mode,I,V,speed,T=ref.iloc[i:i+1200][cols].to_numpy(float).T
        r=1200*int(pred.C[j])/(4*1199)
        on=r>=10
        arrow=int(np.sign(pred.D[j]))*coin[j]
        mirror=int(np.sign(pred.D0[j]))*coin[j]
        ratios=R.iloc[j,1:].to_numpy().reshape(2,2)[::coin[j]]
        possible=ratios[:,1]!=0
        narrow=possible&(2*ratios[:,0]<=3*ratios[:,1])
        u=u/360%1
        bits=B[j,::coin[j]]
        assert np.array_equal(bits,(u<.36)|((u>=.45)&(u<.56)))
        valid=np.isfinite([mode,I,V,speed]).all()
        fixed=np.all(mode==mode[0])
        code=int(mode[0]) if fixed else -1
        m,s=speed.mean(),speed.std()
        a=abs(m)<=1 and s<=1
        g=m>=15 and s<=.1*m
        p=(I*V).mean()
        group='missing' if not valid else 'switch' if not fixed else (
          'ON' if code==12 and g and abs(p)>=1000 else
          'OFF' if code in (3,4,5,27) and a and abs(p)<=100 else
          'rot_low' if g and abs(p)<=100 else 'rot_other' if g else
          'slow' if a else 'other')
        rmatch=on and g and abs(r-m)<=.05*m
        d=(np.diff(u)+.5)%1-.5
        k=pred.k[j]
        steps=np.convolve(d,np.ones(k),'valid')
        qlo,qhi=np.min(d),np.max(d)
        quality=qlo>=.005 and qhi<=.085
        interval=work(bits,T[:-1]) if np.isfinite(T).all() else None
        if np.isfinite(T).all():assert possible[0]==(interval is not None)
        lo,hi=interval if interval else (np.nan,np.nan)
        qpower=2*np.pi*np.mean(T[:-1]*d)*20
        phat=45000*(r/75)**3 if on else 0
        out.append(dict(id=j,start=int(i),t=t[0],mode=code,group=group,
            coin=coin[j],rpm=m,sd=s,r=r,p=p,I=I.mean(),V=V.mean(),T=T.mean(),
            shaft=(T*speed).mean()*np.pi/30,mag=int(on),arrow=arrow,mirror=mirror,
            tri=int(rmatch and arrow==1),rmatch=int(rmatch),phat=phat,
            factor2=int(abs(p)*.5<=phat<=2*abs(p)),risk=int(valid and fixed and g and abs(p)<=100 and rmatch and arrow==1),
            speedband=int(speed.min()>=6 and speed.max()<=102 and speed.max()<=1.5*speed.min()),
            angleband=int(quality and qhi<=1.5*qlo),absband=int(quality),arc=int(steps.min()>=.11 and steps.max()<=.18),
            unique=int(narrow[0])-int(narrow[1]),full=int(possible[0])-int(possible[1]),no_rev=int(not possible[1]),
            neither=int(not narrow.any()),both=int(narrow.all()),width=hi-lo,plo=lo,phi=hi,
            nominal=qpower,contained=int(lo-1e-7<=qpower<=hi+1e-7),exclude=int(lo>0 or hi<0),
            absT=np.mean(abs(T)),vabs=np.mean(abs(I*V))))
    z=pd.DataFrame(out)
    z.to_csv(P/'field_scores.csv',index=False,float_format='%.10g')
    a=z[z.group=='ON']
    b=z[z.group=='OFF']
    def hits(X,k):
        return int(X[k].sum())
    def subset(x):
        return dict(n=len(x),power=summary(x.p),rpm=summary(x.rpm),shaft=summary(x.shaft),torque=summary(x['T']),
            moving=hits(x,'mag'),arrow_ok=int(sum(x.arrow==1)),mirror_ok=int(sum(x.mirror==1)),
            mirror_zero=int(sum(x.mirror==0)),log10_fair_baseline=baseline(len(x),int(sum(x.arrow==1))),
            abs_correct=int(sum(x.full==1)),abs_wrong=int(sum(x.full==-1)),unique=int(sum(x.unique==1)),
            wrong=int(sum(x.unique==-1)),**{k:hits(x,k) for k in ['factor2','rmatch','tri','risk','angleband',
            'speedband','absband','arc','no_rev','both','neither']})
    def intervals(x):
        q=x[x.width.notna()]
        return dict(n=len(q),width=summary(q.width),lo=summary(q.plo),hi=summary(q.phi),
            contains=hits(q,'contained'),excludes_zero=hits(q,'exclude'),
            abs_band=hits(q,'absband'),miss_within_abs_band=int(sum((q.absband==1)&(q.contained==0))),
            same_sign_as_dc=int(sum(((q.plo>0)&(q.p>0))|((q.phi<0)&(q.p<0)))))
    risks=z[z.risk==1]
    cols=['start','mode','rpm','sd','r','p','vabs','I','V','T','shaft','plo','phi','nominal']
    risk_examples=json.loads(risks[cols].sort_values('start').head(10).to_json(orient='records'))
    result=dict(n=len(z),modes={int(k):int(v) for k,v in Counter(z['mode']).items()},
        ON=subset(a),OFF=subset(b),counts=dict(Counter(z.group)),
        all_risk=hits(z,'risk'),risk_examples=risk_examples,
        work_all=intervals(z),work_on=intervals(a),spearman=None,primary=False,energy=False,band=False)
    if len(a):
        result['rpm_error']=summary(abs(a.r/a.rpm-1))
        result['power_ratio']=summary(a.phat/abs(a.p))
        result['days']=len(set((a.t//86400).astype(int)))
        result['days_off']=len(set((b.t//86400).astype(int)))
        result['energy']=bool(a.factor2.mean()>=.6)
        result['band']=bool((a.unique==1).mean()>=.8 and not (a.unique==-1).any())
        if len(a)>1 and a.r.nunique()>1 and abs(a.p).nunique()>1:
            result['spearman']=float(spearmanr(a.r,abs(a.p)).statistic)
    if min(len(a),len(b))>=10:
        result['primary']=bool(a.mag.mean()>=.9 and b.mag.mean()<=.1 and a.tri.mean()>=.9)
    dump('field_result.json',result)

if __name__=='__main__':assess()
