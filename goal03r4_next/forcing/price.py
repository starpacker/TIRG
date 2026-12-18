"""Conservative inversion of eleven frozen fixed-cap products."""
from pathlib import Path
from mpmath import iv
from fractions import Fraction as F
import json,hashlib
here=Path(__file__).resolve().parent
iv.dps=45
R=iv.mpf
def receipt():
    freeze=(here/'freeze.md').read_text('utf8')
    for n in ('launch.py','cover.py','engine.c'):
        assert hashlib.sha256((here/n).read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper() in freeze
    rows=[json.loads(r) for r in (here/'moments.jsonl').read_text('ascii').splitlines()]
    assert [x['j'] for x in rows]==list(range(256))
    assert all(len(bytes.fromhex(x['sha']))==32 for x in rows) and len({x['sha'] for x in rows})==256
    assert all(len(x['total'])==11 for x in rows)
    print('CPU reported',sum(x['cpu'] for x in rows))
    out=[]
    names='e2 o2 e4 e2o2 o4 e6 e4o2 e2o4 o6 q s'.split()
    for i,(name,cap,tail,test) in enumerate(zip(names,
            '8 6 45 36 30 700 500 400 350 .010 .000056'.split(),
            '1.08e-7 1.02e-7 2.22e-6 1.67e-6 1.11e-6 8.67e-6 8.71e-6 7.09e-6 4.87e-6 0 0'.split(),
            '.002 .045 .002 .04 .24 .002 .035 .18 1 24 1e6'.split())):
        S=sum(x['total'][i] for x in rows)
        assert type(S)==int and S<0
        q=(R(S)/2**44-10)/2**24
        t=min(R(test),R('.99')/R(cap))
        result=((1-iv.exp(q))/t+R(tail))/R('.62632568')
        print(name,S,max(x['peak'][i] for x in rows),result.b)
        out.append(result)
    cost=11*iv.exp(-R(10))
    assert cost<R('.0004994')
    print('sd upper',iv.sqrt(out[-1]).b,'risk',cost.b)
    return out
if __name__=='__main__':
    assert __debug__
    receipt()
