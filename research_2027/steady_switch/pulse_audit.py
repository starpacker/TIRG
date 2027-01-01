"""Unblinded diagnostics and held-out Stage II scoring. Never export an assignment or random key."""
import json
from pulse_source import *
from score_field import fetch,summary
from pulse import events,current_fit,rpm4,read
from clock_inputs import runs
from seal import dump
def get_table(kind):
    if kind=='pulse':return runs(power=True)
    f=S1TAB if kind=='early' else D/'S2.xlsx'
    if kind=='middle':assert digest(f,'md5')=='c4e6f4959a78d38db89fbb7e5e1abbbd'
    if kind=='remaining':
        from seal import TAB
        f=TAB
    t=pd.read_excel(f)
    t['stamp']=t.Date.astype(str).str.extract(r'(\d{8}_\d{6})')
    t=t[t.stamp.notna()].copy()
    if kind=='remaining':t=t[t.stamp.isin(cohort(kind)[1])]
    return t

def analyse(kind):
    z,idx,sign=fetch(kind)
    assert digest(P/kind/'amps.npy')==json.load(open(kind+'_commit.json'))['sha256_amps']
    z['sign']=sign
    z=z.iloc[np.argsort(idx)].reset_index(drop=True)
    src,names=cohort(kind)
    q=get_table(kind)
    z['stamp']=list(names)
    y=z.merge(q,on='stamp',how='inner',validate='one_to_one').sort_values('stamp').reset_index(drop=True)
    for c in ['Volts','Torque','RPM','Inverter','Current']:y[c]=y[c].astype(float)
    y=y[y.RPM>=30].copy()
    y['day']=y.stamp.str[:8]
    with zipfile.ZipFile(src) as a:
        for j,g in y.iterrows():
            x=mat(a,names[g.stamp],['RPM'])[0][:120000]
            assert read(x[::int(g.sign)]<2.5)['N']==g.N
            for k in [1,2,3,4,5,6,7,8,9]:
                e=events((x<k/2).astype('uint8'))
                d=np.diff(e)
                long=d>1.5*np.median(d) if len(d) else np.array([],dtype=bool)
                b=float(np.mean(long)) if len(d) else 0.
                y.loc[j,'div'+str(k)]=3 if .2<=b<=.45 else 4
                y.loc[j,'n'+str(k)]=len(e)
                if k==5:
                    y.loc[j,'m_frac']=b
                    if long.any():
                        mid=np.rint(.5*(e[1:]+e[:-1])[long]).astype(int)
                        y.loc[j,'midpoint']=np.median(x[mid])
                    if len(d):
                        y.loc[j,'short_fraction']=float(np.mean((d*g.RPM/120000>=.125)&(d*g.RPM/120000<.375)))
            y.loc[j,'rawW']=rpm4(x)
    if kind in ['middle','remaining']:
        assert (y.divisor==y.div5).all()
    else:y['divisor']=y.div5
    y['rate']=y.N/y.divisor
    y['truth']=np.where(abs(y.N/y.RPM-3)<=.15,3,np.where(abs(y.N/y.RPM-4)<=.15,4,0))
    y['P']=-y.RPM*y.Torque*2*np.pi/60
    y['arrow_ok']=y.sign*y.direction>0
    y['hit']=abs(y.rate/y.RPM-1)<=.05
    y['class_ok']=y.divisor==y.truth
    for k,x in [('fix3',y.N/3),('fix4',y.N/4),('auto',y.rate),('spectrum',y.welch)]:
        for key,v in current_fit(x,y.Current).items():y[k+key]=v
    if kind in ['middle','remaining']:
        # Precommitted forecasts use direct current (spreadsheet may have last-place rounding).
        y['autoVhat']=y.Vhat
        y['autoThat']=y.That
        y['autoWhat']=y.What
    def detail(g):
        w=g[g.P>=5]
        low=g[g.P<5]
        r=g[g.divisor==3]
        def hits(x):return int((abs(x/g.RPM-1)<=.05).sum())
        return dict(n=len(g),pred3=len(r),pred4=len(g)-len(r),unknown=int(sum(g.truth==0)),
            type_ok=int(sum(g.class_ok)),arrow3=int(r.arrow_ok.sum()),N3=hits(g.N/3),N4=hits(g.N/4),
            auto=hits(g.rate),bit_spectrum=hits(g.welch),raw_spectrum=hits(g.rawW),
            P_n=len(w),P_hits=int(sum(abs(w.autoWhat/w.P-1)<=.15)),P_relative=summary(abs(w.autoWhat/w.P-1)),
            P_low_n=len(low),P_low_abs=summary(abs(low.autoWhat-low.P)),
            T_abs=summary(abs(g.autoThat-abs(g.Torque))),V_abs=summary(abs(g.autoVhat-g.Volts)),
            power_methods={k:int(sum(abs(w[k+'What']/w.P-1)<=.15)) for k in ['fix3','fix4','spectrum']})
    allq=detail(y)
    allq.update(type_pass=bool(allq['type_ok']>=.95*len(y)),rate_pass=bool(allq['auto']>=.95*len(y)),
        four_pass=bool(allq['pred4']>=.8*len(y)),better_fixed=bool(allq['auto']>max(allq['N3'],allq['N4'])),
        energy_pass=bool(allq['V_abs'][2]<=2 and allq['T_abs'][2]<=.04 and allq['P_n'] and allq['P_hits']>=.8*allq['P_n']))
    out=dict(overall=allq,days={d:detail(g) for d,g in y.groupby('day')},
        bins={f'{lo}':detail(g) for lo in [30,300,600,900,1200,1500,1800,2100] if len(g:=y[(y.RPM>=lo)&(y.RPM<(300 if lo==30 else lo+300))])},
        n_inputs=len(z),n_table=len(q),missing=sorted(set(z.stamp)-set(q.stamp)),
        extra=sorted(set(q.stamp)-set(z.stamp)),transitions=y.stamp[y.divisor.ne(y.divisor.shift(1))].tolist(),
        thresholds={str(k/2):dict(three=int(sum(y['div'+str(k)]==3)),
            agree=int(sum(y['div'+str(k)]==y.div5)),count=summary(y['n'+str(k)]/y.RPM)) for k in range(1,10)},
        midV=summary(y[y.divisor==3].midpoint) if 'midpoint' in y else None)
    y.to_csv(P/(kind+'_audit.csv'),index=False)
    dump(kind+'_audit.json',out)

if __name__=='__main__':analyse(sys.argv[1])
