"""Frozen across-day collision + stricter exploratory subsets. No key export."""
import pandas as pd
import numpy as np
from seal import P,dump,FIELD
from pathlib import Path

def prepare():
    s=pd.read_csv(P/'field_scores.csv').join(pd.read_csv('field_pred.csv')[['C','D','k']])
    s['day']=s.t//86400
    s['D']=s['D']*s.coin
    s['p']=s.p.abs()
    return s[(s.group=='ON')&(s.arrow==1)].sort_values('start').reset_index(drop=True)

def match(x,keys):
    c=x.merge(x,on=keys)
    c=c[(c.day_x!=c.day_y)&(c.p_x>c.p_y)]
    return c

def oracle(x,keys,factor):
    # intervals for forecasts at multiplicative tolerance factor: [p/factor, p*factor]
    misses=0
    for _,w in x.groupby(keys):
        p=np.sort(w.p.to_numpy())
        best=max(np.searchsorted(p,p*(factor**2),side='right')-np.arange(len(p)))
        misses+=len(w)-best
    return int(misses)

def main():
    x=prepare()
    out={}
    eligible=match(x,['C'])
    exact=match(x,['C','k','D'])
    positive=exact[(exact.absband_x==1)&(exact.absband_y==1)&(exact.plo_x>exact.phi_y)&
                   (exact.shaft_y>exact.p_y)&(exact.shaft_x>exact.p_x)]
    screened=positive[(positive.shaft_x<1.5*positive.p_x)&(positive.shaft_y<1.5*positive.p_y)&
                      (abs(positive.rpm_x/positive.rpm_y-1)<.01)]
    for key,c in [('registered',eligible),('signed',exact),('shaft_crosscheck',positive),('exploratory',screened)]:
        out[key]=dict(n=len(c))
        if not len(c):continue
        ratio=c.p_x/c.p_y
        row=c.loc[ratio.idxmax()]
        out[key].update(over2=int((ratio>2).sum()),ratio=float(ratio.max()),worst_case_min_factor=float(np.sqrt(ratio.max())),
             rows=x[x.start.isin([row.start_x,row.start_y])].sort_values('p')[['start','t','C','k','D','rpm','sd','p','T','shaft','phat','plo','phi']].to_dict('records'))
    for keys in [['C'],['C','k','D']]:
        out['oracle_'+'_'.join(keys)]={str(r):oracle(x,keys,r) for r in [1.1,1.25,1.5,2]}
    dump('comparison.json',out)

if __name__=='__main__':main()
