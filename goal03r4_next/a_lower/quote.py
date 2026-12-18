"""Assemble startup A using the audited time-block PSD and the existing power bound."""
import sys,json,subprocess
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import wick4
here=Path(__file__).resolve().parent
r3=here.parents[1]/'goal03r3'
lo=F('1.29299006848')
hi=F('1.29376061711')
def bracket():
    L,H=wick4.price(F(14,5),True)
    print('Z2',L.a,H.b)
    assert wick4.rr(lo)<L<H<wick4.rr(hi)
    assert F('1.273')<lo<hi<F('1.313')
def backward(d,amounts):
    e,o,s=amounts
    assert e>0 and o>0 and s<0
    energy=[F(d['forms'][k+str(t)]) for t in (0,1,8) for k in ('even','odd')]
    args=[*energy,0,e*F('1.273')/lo,o*F('1.273')/lo,s*F('1.313')/hi]
    cmd=[sys.executable,'-X','utf8','-B',str(r3/'combined.py'),'back',*map(str,args)]
    lines=subprocess.check_output(cmd).decode().strip().splitlines()
    print('\n'.join(lines[:-1]))
    assert lines[-1].startswith('receipt ')
    r={k:F(v) for k,v in json.loads(lines[-1][8:]).items()}
    M=F(d['power']['second'])
    m=r['mean']
    assert r['weighted_mean']==m and m*10**6+r['signed']+r['cross']==F('-.106401')
    assert M>m*F('2.36') and m>F(d['back']['mean'])
    cost=2*m*m/M
    r.update(M=M,kl=cost,Q=cost/2,ratio=cost/F(d['kl']['al']))
    print('even2 odd2 signed cross mean M KL lower Q lower ratio',
          *[float(r[k]) for k in ('even2','odd2','signed','cross','mean','M','kl','Q','ratio')])
    return r
def digest(path):
    return sha256(path.read_bytes().replace(b'\r\n',b'\n') if path.suffix=='.txt' else path.read_bytes()).hexdigest()
def run():
    bracket()
    data=r3/'thermal.txt'
    print('original SHA256',digest(data))
    d=json.loads(data.read_text(encoding='utf-8').splitlines()[-1])
    print('original mean M KL',float(F(d['back']['mean'])),float(F(d['power']['second'])),float(F(d['kl']['al'])))
    print('analytic partition only')
    base=backward(d,[F(d['back'][k]) for k in ('even2','odd2','signed')])
    price=here/'price.txt'
    row=price.read_text(encoding='utf-8').splitlines()[-1]
    assert row.startswith('receipt ')
    print('price.txt and angular.npz SHA256',digest(price),digest(here/'angular.npz'))
    print('analytic partition + simultaneous 2^i, j=1..32')
    new=backward(d,list(map(F,json.loads(row[8:]))))
    assert new['kl']>base['kl']
    print('receipt '+json.dumps(dict(partition=base,angular=new),default=str))
if __name__=='__main__':
    assert __debug__
    run()
