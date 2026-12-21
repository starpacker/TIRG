"""Cross the positive-frequency source with the exact same stationary columns."""
from energy import *
from collections import Counter
from math import isqrt
import struct,hashlib
here0=here.parent
P=10**18
W=10**22
Q=1<<40
R0=R*500
def read(f):return json.loads((here0/(f+'.json')).read_bytes())
rows=struct.Struct('=16s16sH')
basis=struct.Struct('<16sqq')
def combine(ov,space):
    from itertools import product
    meta=read('density_high/checked')['source']
    assert json.loads((space/'head.json').read_bytes())==meta
    prices=read('density_overlap/checked')
    assert meta['R']==144 and meta['C']=='51/50' and meta['grid']==Q
    rates=[1487+4500*sum(k*k for k in a)for a in product(range(-3,4),repeat=3) if sum(k*k for k in a)<=9]
    assert rates[61]==1487
    total=Counter()
    stats=Counter()
    charges=Counter()
    count=hits=nn=norm=0
    mixed=[0]*meta['n']
    for j in range(128):
        tmp={}
        for key,raw,m in rows.iter_unpack((ov/('d'+str(j))).read_bytes()):
            z=int.from_bytes(raw,'little',signed=True)
            bare=key[1:].rstrip(b'\x00')
            assert len(bare)+key[0]==m
            a=sum(rates[i-1]for i in bare)+1487*key[0]
            assert a and a!=R0
            count+=1
            # Metric (H-144)_+ plus H/10.
            d=max(0,a-R0)
            den=10*d+a
            total[a]+=z*z
            stats[a]+=1
            if d:
                y=isqrt(500*d*(10*z*(W//P))**2)//den
                assert key not in tmp
                tmp[key]=y if z>=0 else -y
        for key,k,v in basis.iter_unpack((space/('p'+str(j))).read_bytes()):
            norm+=v*v
            nn+=1
            if key in tmp:
                assert k<0
                mixed[-k-1]+=tmp[key]*v
                hits+=1
        if j%32==31:print('cross',j+1,hits,file=sys.stderr,flush=True)
    assert count==prices['output_orbits'] and nn==meta['entries'] and norm==meta['norm2']
    return dict(rows=count,grid=P,dual_grid=W,column_grid=Q,hit=hits,
        histogram=[[k,stats[k],total[k]]for k in sorted(total)],dot=mixed)
if __name__=='__main__':print(json.dumps(combine(*map(Path,sys.argv[1:3])),separators=(',',':')))
