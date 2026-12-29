"""Variance of the precise quadratic statistic for a reversible Gaussian control.
All covariances/weights analytic. No simulated paths. Normalized physical time
is converted to engineering units to match the supplied file."""
from pathlib import Path
import json
import numpy as np
def stress(c,S,mode):
    b=[20.,13.][mode]
    h=.012
    w=h*np.exp(-b*h*np.arange(1,len(c)))
    H=S*w@(1-c[1:])
    threshold=S/(b*(1+b*S))
    n=667
    grid=np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
    C=S*np.exp(-grid*h/S)
    a=np.zeros(n)
    a[0]=w.sum()/n
    a[1:len(c)]=-w/2/(n-np.arange(1,len(c)))
    Q=a[grid]
    assert abs(Q.sum())<1e-11
    # 4 replicates for zero mode, 4x6 real coordinates for first.
    # Projecting out global mean affects one chain combination only.
    m=[4,24][mode]
    QC=Q@C
    if mode==0:
        P=Q-Q.mean(axis=0,keepdims=True)-Q.mean(axis=1,keepdims=True)+Q.mean()
        PC=P@C
    else: PC=QC
    mu=((m-1)*np.trace(QC)+np.trace(PC))/m
    var=2*((m-1)*(QC*QC.T).sum()+(PC*PC.T).sum())/m**2
    assert var>0
    if mode==1:
        assert abs(mu-S*w@(1-np.exp(-h*np.arange(1,len(c))/S)))<1e-14
    print(mode,b,*['%.8f'%x for x in [H,threshold,100*(H/threshold-1),100*np.sqrt(var)/threshold,(H-mu)/np.sqrt(var)]])
print('R r_eng mode rate H threshold gap_pct OU_sd_pct residual_in_OU_sd')
for p in json.loads((Path(__file__).resolve().parents[1]/'scale/active_calibration.json').read_text()):
    for r,row in zip(p['rs'],p['rows'],strict=True):
        for i,key in [(1,'first'),(0,'zero')]:
            print(p['R'],r,end=' ')
            stress(np.array(row['acf_'+key]),row['S'+str(i)],i)
