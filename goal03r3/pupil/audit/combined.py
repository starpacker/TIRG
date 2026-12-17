"""Both frozen interim and final backward levels on the same joint event."""
import symmetric as S
import endpoint
from hashlib import sha256
from heat_profile import certify
from fractions import Fraction as F
def run():
    certify()
    endpoint.audits()
    files=[S.here/name for name in ('tails_256.npz','tails_512.npz','extra_256.npz','extra_512.npz','main.npz')]
    digests=[sha256(p.read_bytes()).hexdigest() for p in files]
    for path,d in zip(files,digests):print(path.name,d,flush=True)
    with S.np.load(files[0]) as a,S.np.load(files[1]) as b:
        assert S.np.array_equal(a['sha'],b['sha'][:256])
        assert (b['top']>=a['top']).all()
    e,o,u=S.back((256,512),(256,512))
    assert digests==[sha256(p.read_bytes()).hexdigest() for p in files]
    a=(u+F('.106401'))**2/(64*(319000*e+709000*o))
    print('positive weighted forward crossing',float(a),float(a)**.5)
    return e,o,u
if __name__=='__main__':run()
