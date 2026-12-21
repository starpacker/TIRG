"""Exact one-sided residual after the 782 weights are jointly adjusted."""
from extend import *
def fixed():
    coeff,control=load_control()
    fitted=json.loads((here/'fitted.json').read_bytes())
    assert [h.hex() for h in control]==[h for h,v in fitted]
    return coeff,{bytes.fromhex(h):int(v) for h,v in fitted}
if __name__=='__main__':print(json.dumps(run(fixed),indent=1))
