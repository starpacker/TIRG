"""Recompute all 6 frozen static-scale pairs; no arrow observables."""
from itertools import combinations
import json
from pathlib import Path
import numpy as np
def run():
    seeds={3:793,4:794,5:795,6:890};meta={};lag={}
    for R,seed in seeds.items():
        f=Path(f'R{R}_static_camera_202612270{seed}')
        meta[R]=json.loads(f.with_suffix('.json').read_text())
        lag[R]=json.loads(f.with_name(f.name+'_lags.json').read_text())
    rows=[]
    for a,b in combinations(seeds,2):
        assert meta[a]['noise']==meta[b]['noise'] and meta[a]['cameras']==meta[b]['cameras']
        for i,k in enumerate((9,18,45)):
            A,B=meta[a]['rows'][i],meta[b]['rows'][i];X,Y=lag[a]['rows'][i],lag[b]['rows'][i]
            assert A['shell']==B['shell']==X['shell']==Y['shell']==k
            d=np.array(Y['observed_acf'])-np.array(X['observed_acf'])
            se=np.hypot(np.array(X['chain_jackknife_SE'][5:]),np.array(Y['chain_jackknife_SE'][5:]))
            rows.append(dict(pair=[a,b],shell=k,SNR=[A['SNR'],B['SNR']],frame_over_tau=[A['frame_over_tau'],B['frame_over_tau']],relative_SNR_change=B['SNR']/A['SNR']-1,relative_frame_ratio_change=B['frame_over_tau']/A['frame_over_tau']-1,observed_lag_difference=d.tolist(),combined_SE=se.tolist(),nominal_z=(d/se).tolist()))
    out=dict(scope='all six pairwise frozen R3/R4/R5/R6 time-symmetric static camera diagnostics, no equivalence or KL gate',rows=rows,max_relative_SNR=max(abs(r['relative_SNR_change'])for r in rows),max_relative_frame_ratio=max(abs(r['relative_frame_ratio_change'])for r in rows),max_abs_observed_lag=max(max(map(abs,r['observed_lag_difference']))for r in rows),max_abs_nominal_z=max(max(map(abs,r['nominal_z']))for r in rows))
    Path('R3_R4_R5_R6_camera_comparison.json').write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items()if k!='rows'})
if __name__=='__main__':run()
