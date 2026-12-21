"""Reuse the all-column integer enclosure with the integrated source added."""
from static_lag import *
sys.path.insert(0,str(here.parent/'density_phase_lowround'))
import runpy
residual=runpy.run_path(str(here.parent/'density_phase_lowround/check.py'))['residual']
def verify(folder):
    with gr.library('../density_phase_lag/shift')as api:
        keys,values,count=create(api)
    assert count<=2400000
    with np.load(folder/'lag.npz')as src:
        assert np.array_equal(keys,src['keys']) and np.array_equal(values,src['grid'])
    stop=int(np.searchsorted(keys,7<<56))
    source={decode(int(k)):F(int.from_bytes(v.tobytes(),'little',signed=True),2**58)
        for k,v in zip(keys[:stop],values[:stop])}
    x=np.load(folder/'lag_x.npy')
    assert abs(x).max()<19000
    ans=residual(x,source)
    return dict(**ans,grid_hash=hashlib.sha256(keys.tobytes()+values.tobytes()).hexdigest(),
        base_pairs=(len(data(X)[1])*len(data(Y)[1])-1),raw_terms=count,low=stop)
if __name__=='__main__':
    obj=verify(Path(sys.argv[1]))
    if (here/'low.json').exists():assert obj==json.loads((here/'low.json').read_bytes())
    print(json.dumps(obj,indent=1))
