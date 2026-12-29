"""Real stationary correlation diagnostics. Only archived finite-burn summaries.
No stochastic computation. Bounds are conditional on exact population inputs.
"""
from pathlib import Path
import json, math
import numpy as np
def calc(c,v,z):
    n=len(c)
    M=c[np.abs(np.subtract.outer(np.arange(n),np.arange(n)))]
    u=math.exp(-z*v)
    b=u**np.arange(n)
    d=np.zeros(n)
    for j in range(n-1): d[j+1]=u*d[j]+c[j+1]
    W=np.stack([b,d],axis=1)
    A=W.T@np.linalg.solve(M,W)
    a=A[0,0]; h=1/(1-u*u)-A[0,1]; k=A[1,1]+1/(1-u*u)
    assert np.linalg.eigvalsh(M).min()>0 and h*h>=a*k
    upper=(h+math.sqrt(h*h-a*k))/a
    direct=c@b+u**n/(1-u)
    upper=min(upper,direct)
    assert z*v<math.pi
    floor=v/(2*math.tanh(z*v/2))-1/z
    B=v*(upper-.5)-floor
    direct_B=v*(direct-.5)-floor
    test=z*(1/B-z-1)
    margin=(1/(z+1)-direct_B)/(v*sum(b[1:]))
    return np.array([B, test, direct_B,margin])
def run():
    for v in [.02,.16]:
        for z in [1,4]:
            t=v*np.arange(51)
            for c,expected in [(np.exp(-t),1/(z+1)),
             ((np.exp(-t*.4)+np.exp(-t*1.6))/2,(1/(z+.4)+1/(z+1.6))/2)]:
                B,b,_,m=calc(c,v,z)
                assert B>expected-1e-11 and b<1e-10 and m<=1e-10
    print('OU and reversible mixture controls PASS')
    print('Diagnostic ONLY. No confidence interval and no positive population conclusion.')
    print('R r_eng mode T/chi z U_cap lower_raw U_tail tolerance')
    for p in json.loads((Path(__file__).resolve().parents[1]/'scale/active_calibration.json').read_text()):
        for r,row in zip(p['rs'],p['rows'],strict=True):
            for i,key,z in [(1,'first',1.),(0,'zero',4.)]:
                c=np.array(row['acf_'+key])
                assert len(c)==51 and abs(c[0]-1)<1e-14
                c[0]=1.
                s=row['S'+str(i)]
                t=row['tau_'+('first_shell' if i else 'zero')]
                print(p['R'],r,i,'%.6f'%(t/s),z,*['%.8f'%x for x in calc(c,.012/s,z)])
if __name__=='__main__':run()
