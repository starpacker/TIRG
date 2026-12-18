"""Conditional launch price from the original two frozen tests and corrected analytic majorant."""
from pathlib import Path
from fractions import Fraction as F
from mpmath import iv
import json,hashlib
here=Path(__file__).resolve().parent
iv.dps=48
R=iv.mpf
def receipt():
    freeze=(here/'freeze.md').read_text('utf8')
    for n in ('affine.c','launch.py','warrant.py'):
        assert hashlib.sha256((here/n).read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper() in freeze
    assert '18*f*f' in (here/'warrant_fix.py').read_text('utf8')
    rows=[json.loads(r) for r in (here/'affine.jsonl').read_text('ascii').splitlines()]
    assert len(rows)==512 and [x['j'] for x in rows]==list(range(512))
    assert all(len(bytes.fromhex(x['sha']))==32 for x in rows)
    assert len({x['sha'] for x in rows})==512
    print('CPU reported',sum(x['cpu'] for x in rows))
    paid=[]
    for i,(cap,tail) in enumerate([('6','8.42e-9'),('.25','8.85e-12')]):
        S=sum(x['total'][i] for x in rows)
        assert type(S)==int and S<0
        q=(R(S)/2**44-R('9.2'))/2**25
        c=((1-iv.exp(q))*R(cap)/R('.999')+R(tail))/R('.62632568')
        print('test, sum, raw mean, peak',i,S,sum(x['mean'][i] for x in rows)/512,max(x['peak'][i] for x in rows))
        print('quadratic price, root',c.b,iv.sqrt(c).b)
        paid.append(c)
    cost=2*iv.exp(-R('9.2'))
    print('extra joint failure',cost.b)
    assert cost<R('.00020208')
    return paid
if __name__=='__main__':
    assert __debug__
    receipt()
