"""Take the next 440 nonstationary residual coordinates; old directions stay fixed."""
from choose import *
def prepare():
    raw,control,coeff=initial()
    for h,x in json.loads((here/'extra.json').read_bytes()):
        H=bytes.fromhex(h);v=int(x)
        assert H not in control
        control[H]=v
        add(raw,H,v)
    extra=trial(raw,control,440)
    return [[h.hex(),str(x)] for h,x in extra.items()]
if __name__=='__main__':print(json.dumps(prepare(),indent=1))
