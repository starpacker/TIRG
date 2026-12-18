"""Conditional square and switch charge of the exact two-camera hidden source."""
from pathlib import Path
import sys,json,hashlib
from mpmath import iv
iv.dps=46
R=iv.mpf
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tangent_source'))
import power
def rr(t):
    return R(t.numerator)/t.denominator
def receipt():
    freeze=(here/'freeze.md').read_text('utf8')
    for nm in ('engine.py','field.c','launch.py','bounds.py'):
        assert hashlib.sha256((here/nm).read_bytes().replace(b'\r\n',b'\n')).hexdigest().upper() in freeze
    rows=[json.loads(t) for t in (here/'integral.jsonl').read_text('ascii').splitlines()]
    assert len(rows)==256 and [r['j'] for r in rows]==list(range(256))
    assert len(set(r['sha'] for r in rows))==256
    assert all(len(bytes.fromhex(r['sha']))==32 and len(r['total'])==11 for r in rows)
    data=[sum(r['total'][j] for r in rows) for j in range(11)]
    assert all(type(v)==int and v<0 for v in data)
    b=sum(r['bad'] for r in rows)
    print('reported CPU, outside proof branch',sum(r['cpu'] for r in rows),b)
    print('min row',*[min(r['low'][j] for r in rows) for j in range(20)])
    print('max row',*[max(r['high'][j] for r in rows) for j in range(20)])
    lim=R('1.717')
    cp=list(map(R,'6e-6 6e-8 8e-5 8e-7'.split()))
    limits=[iv.sqrt(lim)*c for c in cp]+[c*c for c in cp]+[cp[j]**2 for j in (0,2)]+[lim]
    tests=list(map(R,['.08','.12','.08','.25']+['.9']*6+['.99']))
    result=[]
    for i,(v,u,l) in enumerate(zip(data,limits,tests)):
        d=u*(1-iv.exp((R(v)/2**44-R('11.5'))/2**24))/(l*R('.62632568'))
        print('price',i,v,d.b)
        result.append(d)
    risk=11*iv.exp(-R('11.5'))
    assert risk<R('.00011144')
    print('additional conditional failure',risk.b)
    return result
def charge(result,verbose=True):
    z,_,_=power.data()
    b=R('.55')/32
    active_o=iv.sqrt(b/(1-b*b/6))
    active_e=b/iv.sqrt(2*(1-b*b/12))
    bad=result[-1].b
    ss=[]
    for i in range(16):
        def tv(j):
            return min((rr(z[k][j])**(R(1)/k)*bad**(R(k-1)/k)).b for k in power.LEVELS)
        # E|L_visible - lambda| over the exceptional field set
        switch=(active_o*tv(-1)+active_e*tv(0))/2
        def weight(j):
            idx=-1 if j%2==0 else 0
            x=rr(z[2][idx]);y=iv.sqrt(rr(z[4][idx]))
            full=y*iv.sqrt(result[j+4])
            if j%2:return full
            shift=R('8e-8') if j==0 else R('1.e-6')
            return min(full.b,(x*shift+y*iv.sqrt(result[8+j//2])).b)
        raw=[weight(j) for j in range(4)]
        gates=[(iv.sqrt(raw[j])+iv.sqrt(raw[j+1]))**2 for j in [0,2]]
        if verbose:print('step',i,*map(lambda a:float(a.b),[*raw,*gates,switch]))
        ss.append(raw+gates+[switch])
        z=power.step(z,power.better)
    total=list(map(sum,zip(*ss)))
    print('four components A_o A_e R_o R_e, accept and reject total squares, switch TV')
    for v in total:print(v.b)
    A,D,V=total[-3:]
    print('total conditional innovation square, rms',(A+D).b,iv.sqrt(A+D).b)
    return A,D,V
if __name__=='__main__':
    assert __debug__
    charge(receipt())
