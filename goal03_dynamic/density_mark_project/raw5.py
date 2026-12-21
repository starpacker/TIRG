"""Replay the direct, unreflected fifth vector for its unsymmetrized eighth output."""
from pathlib import Path
import sys,json,os
os.environ['OPENBLAS_NUM_THREADS']='1'
loc=Path(__file__).resolve().parent
sys.path.insert(0,str(loc.parent/'density_reflect'))
from directed import library,pilot,np
if __name__=='__main__':
    with library()as api:value=pilot(Path(sys.argv[1]),5,api,True)
    ref=json.loads((loc/'raw5.json').read_bytes())['5']
    for k,v in value['negative'].items():np.testing.assert_allclose(v,ref['negative'][k],rtol=1e-8)
