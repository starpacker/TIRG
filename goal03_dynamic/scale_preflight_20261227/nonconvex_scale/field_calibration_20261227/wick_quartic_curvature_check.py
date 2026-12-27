"""Check base time curvature against independent exact fixed-gap Wick code."""
import json,numpy as np
from pathlib import Path
src=Path('gaussian_fixed_gap_wick_coefficient.py').read_text().replace('def model(R,order=24):','def model(R,order=24,lag=.004):').replace('T=.004','T=lag')
ns={'__name__':'check'};exec(compile(src,'gaussian_fixed_gap_wick_coefficient.py','exec'),ns)
R=3;base=json.load(open('WICK_QUARTIC_NEUTRAL_RESPONSE_R3.json'))['results'];curv=json.load(open('WICK_QUARTIC_TIME_CURVATURE_R3.json'))
h=2e-6;d=ns['model'](3,16,lag=h);e=ns['model'](3,16,lag=2*h);g=.02
for cam,power in [('A',2),('B',1)]:
    # cancel unknown first derivative by quotient difference; exact code independently integrates exponentials.
    numerical=(np.array(e[cam])/(2*h)-np.array(d[cam])/h)*2/h/g**power
    exact=np.array([q['base']for q in curv[cam]])
    rel=np.max(abs(numerical-exact)/np.maximum(abs(exact),1e-10))
    print(cam,'max relative error at small finite lag',rel,flush=True)
    assert rel<.003
