"""Signed low- and high-band dual products in one pass."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_negative'))
from full import *
import itertools
def cross(ov,space):
    meta=read('density_high/checked')['source']
    assert json.loads((space/'head.json').read_bytes())==meta
    assert meta['R']==144 and meta['C']=='51/50' and meta['grid']==Q
    rates=[1487+4500*sum(k*k for k in a)for a in itertools.product(range(-3,4),repeat=3)
           if sum(k*k for k in a)<=9]
    total=Counter()
    stats=Counter()
    count=nn=norm=hi=lo=0
    mixed=[0]*meta['n']
    for j in range(128):
        tmp={}
        for key,raw,m in rows.iter_unpack((ov/('d'+str(j))).read_bytes()):
            z=int.from_bytes(raw,'little',signed=True)
            bare=key[1:].rstrip(b'\x00')
            assert 0<len(bare)+key[0]==m<=14
            a=sum(rates[i-1]for i in bare)+1487*key[0]
            assert a!=R0
            count+=1
            d=a-R0
            total[a]+=z*z
            stats[a]+=1
            if d>0:
                y=isqrt(500*d*(10*z*(W//P))**2)//(10*d+a)
            else:
                y=-isqrt(500*(z*(W//P))**2//(-d))
            assert key not in tmp
            tmp[key]=(y if z>=0 else -y,d>0)
        for key,k,v in basis.iter_unpack((space/('p'+str(j))).read_bytes()):
            norm+=v*v
            nn+=1
            if key in tmp:
                y,high=tmp[key]
                assert high==(k<0)
                mixed[abs(k)-1]+=y*v
                hi+=high
                lo+=1-high
        if j%32==31:print('cross',j+1,lo,hi,file=sys.stderr,flush=True)
    assert count==8417833 and nn==meta['entries'] and norm==meta['norm2']
    return dict(rows=count,grid=P,dual_grid=W,column_grid=Q,positive_hits=hi,negative_hits=lo,
        histogram=[[k,stats[k],total[k]]for k in sorted(total)],dot=mixed)
def project(part,op,x,y=None):
    def names(key):
        if key in ('density_project/cross','density_project/solution','density_project/inverse'):
            return read(key.replace('density_project',part))
        return read(key)
    inv.read=names
    if op=='cross':return cross(x,y)
    if op=='proposal':return inv.proposal(x)
    if op=='verify':return inv.verify(x)
    raise ValueError(op)
if __name__=='__main__':
    print(json.dumps(project(sys.argv[1],sys.argv[2],*map(Path,sys.argv[3:])),separators=(',',':')))
