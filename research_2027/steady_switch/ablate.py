"""Post-unblinding attribution. Refit only on 40 T8 rows. Aggregate output only."""
from seal import TAB,check,dump
from combined import joined
import numpy as np
import pandas as pd

def training():
    check(TAB)
    x=pd.read_excel(TAB)
    s=x.Date.astype(str).str.extract(r'(\d{8}_\d{6})')[0]
    z=x[s.between('20230927_093855','20230927_111858')].copy()
    assert len(z)==40
    return z[['RPM','Torque','Current','Volts']].astype(float)

def matrix(x,n,cols):
    return np.column_stack([np.ones(len(x))]+[{'n':n,'i':x.Current}[c] for c in cols])

def run():
    t=training()
    x=joined()
    assert len(x)==511 and x.stamp.is_unique
    results={}
    for cols in ['n','i','ni']:
        B=np.linalg.lstsq(matrix(t,t.RPM,cols),np.stack([abs(t.Torque),t.Volts],axis=1),rcond=None)[0]
        T,V=(matrix(x,x.rate,cols)@B).T
        if cols=='ni':
            assert np.allclose(T,x.autoThat,atol=1e-6,rtol=0)
            assert np.allclose(V,x.autoVhat,atol=2e-5,rtol=0)
        # Give every torque model the same anonymous rate for the work conversion.
        w=T*x.rate*np.pi/30
        def scores(mask):
            g=mask & (x.P>=5)
            r=abs(w[g]/x.P[g]-1)
            return dict(n=int(mask.sum()),power_n=int(g.sum()),T_MedAE=float(abs(T[mask]-abs(x.Torque[mask])).median()),
                   V_MedAE=float(abs(V[mask]-x.Volts[mask]).median()),P_MedAPE=float(r.median()),P_hits=int(sum(r<=.15)))
        out=dict(coefficients=B.tolist(),total=scores(x.RPM>=30),by_stage={k:scores(x.stage==k) for k in x.stage.unique()})
        results[cols]=out
    dump('ablation.json',results)
if __name__=='__main__':run()
