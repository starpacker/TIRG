"""Startup A with the same underlying first and last powers and no observation-law change."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import json
here=Path(__file__).resolve().parent
def line(folder,name):
    p=folder/(name+'.txt')
    data=p.read_bytes().replace(b'\r\n',b'\n')
    print(name,sha256(data).hexdigest())
    row=data.decode().splitlines()[-1]
    assert row.startswith('receipt ')
    return row[8:]
def quote():
    base=json.loads(line(here.parent,'quote'))['angular']
    rows=json.loads(line(here,'ordered'))
    q=min(rows,key=lambda r:F(r['cross']))
    M=F(line(here,'second'))
    cross=F(q['cross']);signed=F(base['signed'])
    assert cross**2>=(F(q['energy'])+F(q['tail']))*F(q['back'])
    fee=F('.000035405') # rounded upward, in micro units
    mu=(-signed-cross-fee)/10**6
    assert F(base['mean'])<mu and 6*mu<M
    kl=2*mu*mu/M
    assert kl>F('2.03e-8')
    out=dict(cut=q['K'],signed=signed,cross=cross,fee=fee,mean=mu,second=M,kl=kl,Q=kl/2)
    print('cut, signed upper, cross, fee, mean lower, second upper, KL lower, Q lower')
    print(*[float(x) for x in out.values()])
    return out
if __name__=='__main__':
    assert __debug__
    print('receipt '+json.dumps(quote(),default=str))
