from pathlib import Path
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1'
loc=Path(__file__).resolve().parent
sys.path.insert(0,str(loc.parent/'density_shared_cam'))
from paired import evaluate
from fit import suggest
sys.path.insert(0,str(loc.parent/'density_insert'))
from fees import f,project,fees,np
def read(d):return json.loads((loc.parent/(d+'.json')).read_bytes())
def main():
    ref=read('density_exact_end/bounded')
    base=read('density_insert/fees')
    raw=read('density_insert/energy')
    charges=read('density_mark_project/move5')
    nan=np.array([float(t)for t in ref['second']['caps']])
    v=np.array(charges['gram'])
    x=np.array([1.,1.,0.])
    nan[:2]=np.sqrt(x@v@x)
    nan[2]+=read('density_mark_project/raw5')['5']['negative']['8']
    shifted=charges['low']['after'][0]
    W=[]
    for j,i in zip('acd',f.root):
        z=np.array(base['orders'][j])
        z[1:5]=0.
        z[5]-=raw[j][5]
        if j!='c':
            z[9]+=read('density_mark_project/ninth_'+j)['upper']-raw[j][9]
            z[6:9]+=np.array(read('density_mark_project/emit_'+j)['upper'])-np.array(raw[j][6:9])
        print(j,z)
        W.append(project(i,z))
    def pay(WW):
        a=fees(WW)
        q=a['fees'][0]**2/float(read('density_mark_center/camera_checked')['N_camera'])
        y=suggest(q,nan)
        c0,details=evaluate(q,y,nan)
        low_residual=float(charges['low']['delta'][0])*np.sqrt(66.09756262592730/2.974)
        total=float(c0)+sum(a['fees'][1:])+low_residual
        print(nan,shifted,q,float(c0),a['fees'],total,total-shifted-float(ref['second']['certified']))
        return dict(terms=a,dual=q,low_residual=low_residual,negative=nan.tolist(),shift=shifted,projected=details,total=total,
                    loss=total-shifted-float(ref['second']['certified']),lower=float(ref['center'][0])+shifted-total-float(ref['low_fee']))
    return dict(pilot=True,complete_sign=None,reopen=False,gate_D=False,OU=pay(W),OU_and_partial=pay((np.array(W)+np.array(read('density_lag_four/price')['total']['matrix'])*np.array([1,1,1,0])).tolist()))
if __name__=='__main__':
    z=main()
    if '--write'in sys.argv:
        with (loc/'cost.json').open('x',encoding='ascii')as f0:json.dump(z,f0,indent=1);f0.write('\n')

    else:
        ref=json.loads((loc/'cost.json').read_bytes())
        for t in ['OU','OU_and_partial']:
            for key in ['total','loss','lower','dual','negative','shift']:
                np.testing.assert_allclose(z[t][key],ref[t][key],rtol=1e-7,atol=1e-10)
