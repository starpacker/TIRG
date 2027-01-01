"""Describe two sealed pulse tests using only reference-order post-unblinding tables."""
from seal import P,dump
import numpy as np
import pandas as pd

def joined():
    return pd.concat([pd.read_csv(P/(k+'_audit.csv')).assign(stage=k)
                      for k in ('middle','remaining')],ignore_index=True)
def counts(a,b):
    return dict(both=int(sum(a&b)),neither=int(sum(~a&~b)),event_only=int(sum(a&~b)),spectral_only=int(sum(~a&b)))
def main():
    x=joined()
    w=x[x.P>=5]
    q=dict(n=len(x),power_n=len(w),T_med=float(abs(x.autoThat-abs(x.Torque)).median()),
         V_med=float(abs(x.autoVhat-x.Volts).median()),date_ranges=x.groupby('stage').stamp.agg(['min','max']).to_dict('index'),
         overlap=pd.crosstab(pd.cut(x.RPM,[29,300,600,900,1200,1500,1800,2100,5000]).astype(str),x.stage).to_dict('index'))
    f=lambda s: abs(s/x.RPM-1)<=.05
    g=lambda k: abs(w[k+'What']/w.P-1)<=.15
    for k,n in [('auto',x.rate),('spectrum',x.welch),('fix3',x.N/3),('fix4',x.N/4)]:
        q[k]=dict(rpm=int(sum(f(n))),power=int(sum(g(k))),MedAPE=float(abs(w[k+'What']/w.P-1).median()))
    q['speed_pair']=counts(f(x.rate),f(x.welch))
    q['power_pair']=counts(g('auto'),g('spectrum'))
    dump('combined.json',q)
if __name__=='__main__':main()
