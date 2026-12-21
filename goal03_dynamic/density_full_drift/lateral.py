"""Price mixed eight from marked seven and eight, without building the complete target."""
from push import *
def run(path):
    src=json.loads((base/'gradient.json').read_bytes())
    assert g.digest(path)==src['sha256']
    with library('lateral')as api:
        out=np.zeros(5)
        api.lateral.argtypes=[ct.c_char_p,ct.c_void_p]
        n=api.lateral(os.fsencode(path),out.ctypes.data)
        assert n>0,n
    assert abs(out[0]+out[1]+2*out[2]-out[3])<1e-8
    ref=json.loads((base/'raised.json').read_bytes())
    assert abs(out[0]-ref['rows'][3][0][1])<1e-8
    r=np.array(ref['norms'])[0]
    return dict(spectators=n,source=src['sha256'],pair_squares=out.tolist(),
        estimate=[out[3]**.5+out[4]**.5+r[2,2],r[3,2]+r[4,1],r[4,2]])
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
