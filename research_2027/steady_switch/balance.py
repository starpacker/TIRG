"""After scoring, compare instantaneous terminal products to two mean shaft power estimates."""
from combined import joined
from seal import mat,dump
from pulse_source import cohort
import zipfile
import numpy as np

def balance():
    z=joined()
    assert z.stamp.is_unique and len(z)==511
    for stage,g in z.groupby('stage'):
        src,names=cohort(stage)
        with zipfile.ZipFile(src) as a:
            for j,row in g.iterrows():
                v,i=mat(a,names[row.stamp],['Volts','Current'])
                v,i=v[:120000],i[:120000]
                assert len(v)==len(i)==120000 and np.isfinite(v*i).all()
                z.loc[j,'VI']=float(np.mean(v*i))
                z.loc[j,'covVI']=float(np.mean(v*i)-v.mean()*i.mean())
    def summary(g):
        r=g.VI/g.P
        return dict(n=len(g),negative=int(sum(g.VI<0)),above_reference=int(sum(g.VI>g.P)),
            above_prediction=int(sum(g.VI>g.autoWhat)),ratio_median=float(r.median()),ratio_max=float(r.max()),
            abs_cov_median=float(abs(g.covVI).median()),abs_cov_max=float(abs(g.covVI).max()))
    w=z[z.P>=5]
    dump('balance.json',dict(all=summary(z),above5=summary(w),groups={k:summary(g) for k,g in w.groupby('stage')}))
if __name__=='__main__':balance()
