"""Integer update of a frozen 9010-column residual with additional degree <=5 rows."""
from pathlib import Path
import sys,gzip,struct,zlib
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_lowplan'))
import low_check as lc
from low_check import c,s,Counter,F,prod,isqrt,json,ceil

assert __debug__ and s.U==10**25
basefile=here/'base.json.gz'
grid=10**28
R=grid//s.U
G=10**44
unit=10**22
dformat=struct.Struct('=16s16sH')

def cache(old,write):
    z,e,_=lc.reconstruct(old)
    frozen=s.read('density_lowplan/checked')
    assert len(z)==11593 and frozen['error_units']==e
    blob=dict(e=e,rows=[[h.hex(),a]for h,a in sorted(z.items())])
    if write and not basefile.exists():
        with basefile.open('xb')as f:f.write(gzip.compress(json.dumps(blob,separators=(',',':')).encode(),mtime=0))
    assert json.loads(gzip.decompress(basefile.read_bytes()))==blob
def frozen_values():
    info=json.loads(gzip.decompress(basefile.read_bytes()))
    e=info['e']*R
    return {bytes.fromhex(h):(z*R,z*R+e)for h,z in info['rows']}
def source(path):
    rows=json.loads(gzip.decompress(Path(path).read_bytes()))
    d={bytes.fromhex(h):(a,b)for h,a,b in rows}
    assert len(rows)==len(d)
    return d
def merge(*tables):
    d=frozen_values()
    for rows in tables:
        for h,(x,y) in rows.items():
            assert h in d and type(x)==type(y)==int and x<=y
            l,r=d[h]
            d[h]=l+x,r+y
    return d
def fixed(t):
    return ('-' if t<0 else '')+f'{abs(t)//unit}.{abs(t)%unit:022d}'
def up(x):return fixed(ceil(x*unit))
def down(x):return fixed(x*unit//1)
def root(x):
    return F(isqrt(ceil(x*unit**2)-1)+1,unit) if x else F()
def key(H):
    u=H.replace(bytes([c.Z]),b'')
    return bytes([len(H)-len(u)])+bytes(x+1 for x in u)
def full(*tables):
    frozen=s.read('density_lowplan/checked')
    data=merge(*tables)
    center=data.pop(b'')
    rms=Counter()
    neg=Counter()
    err=Counter()
    signs={}
    for H,(a,b)in data.items():
        m=len(H)
        assert 1<=m<=5
        mass=c.mul(H)*500**m
        denom=c.orbit(H)*prod(c.q[i]for i in H)*grid**2
        amount=mass*max(a*a,b*b)
        rms[m]+=-((-G*amount)//denom)
        neg[m]+=-((-G*amount*500)//(denom*c.rate(H)))
        delta=mass*(b-a)**2
        err[m]+=-((-G*delta)//denom)
        # Same signed-endpoint convention as density_overlap/exact.py.
        t=isqrt((abs(a)+b-a)**2*mass*10**36//denom)
        signs[key(H)]=-t if a<0 else t
    high=sum(F(x)for k,x in frozen['negative_squared'].items()if int(k)>5)
    raw=F(sum(neg.values()),G)
    total=root(raw+high)
    energy=F(s.read('density_high/summary')['bands']['144']['energy'])
    return dict(unit='1e-6',center=[down(F(center[0],grid)),up(F(center[1],grid))],
        rows=len(data),negative_low=up(root(raw)),negative_total=up(total),
        by_rank={m:up(root(F(x,G)))for m,x in sorted(neg.items())},
        high_squared_unchanged=up(high),low_interval_width_l2=up(root(F(sum(err.values()),G))),
        max_interval_width=max(b-a for a,b in data.values()),grid=grid,
        energy_fee=up(total*root(energy))),signs
def write_patch(indir,outdir,signs):
    import numpy as np
    assert indir.resolve()!=outdir.resolve()
    assert outdir.is_dir() and not any((outdir/('d'+str(i))).exists()for i in range(128))
    count=0
    seen=set()
    for j in range(128):
        name='d'+str(j)
        raw=bytearray((indir/name).read_bytes())
        a=np.frombuffer(raw,'u1').reshape(-1,34)
        count+=len(a)
        for k in np.flatnonzero((a[:,32]<=5)&(a[:,33]==0)):
            i=int(k)*34
            h,v,m=dformat.unpack_from(raw,i)
            z=h[:1+m-h[0]]
            assert z not in seen and z in signs
            seen.add(z)
            dformat.pack_into(raw,i,h,signs[z].to_bytes(16,'little',signed=True),m)
        with (outdir/name).open('xb')as f:f.write(raw)
    assert len(seen)==len(signs)==11592 and count==8417833
if __name__=='__main__':
    if '--base'in sys.argv:
        cache(Path(sys.argv[sys.argv.index('--base')+1]),'--write'in sys.argv)
    additional=[source(here.parent/'density_seven_low'/'returned.json.gz')]
    old=full()
    changed=full(*additional)
    if '--patch'in sys.argv:
        j=sys.argv.index('--patch')
        write_patch(Path(sys.argv[j+1]),Path(sys.argv[j+2]),changed[1])
    print(json.dumps(dict(old=old[0],with_v7=changed[0]),indent=1))
