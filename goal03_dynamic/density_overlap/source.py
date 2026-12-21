"""Assemble the polynomial source for one generator solve, without replacing any history."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_peak'))
import join
sys.path.insert(0,str(base.parent/'density_four'))
import joint4 as jo
from joint4 import c,read,F,ceil,Counter,U,P,prod,grid,struct,zlib,json
assert join.old.c is c
def selection():
    coeff,cols=jo.selected()
    fifth=read('density_fifth/five')
    other={bytes.fromhex(k):(F(l),F(r))for tag,k,l,r in fifth['rows']if not tag}
    assert not other.keys()&coeff.keys() and len(other)==10743
    assert all(len(H)==5 and H==c.canon(H) and c.mom(H)==c.zero for H in other)
    live=[h for h,(l,r)in other.items()if l*r>0]
    assert len(live)==4714 and all(a*b>0 or a==b==0 for a,b in other.values())
    coeff.update(other)
    ctrl=list(dict.fromkeys(cols+live))
    assert len(ctrl)==9010
    return coeff,ctrl
def terminal():
    old=join.old
    saved=old.measure
    result={}
    def retain(gen):
        scale=c.B*old.grid
        for rows in gen:
            for H,(a,b,e)in rows.items():
                lo=(a-e)*P//scale
                hi=-(((-a-e)*P)//scale)
                assert H not in result and 0<=hi-lo
                result[H]=lo,hi
        return len(result),dict(inside=None)
    try:
        old.measure=retain
        answer=join.static()
    finally:old.measure=saved
    assert answer['equal_time']==361 and answer['orbits']==len(result)==636621
    return result
def assemble(work,cols,coeff):
    data=terminal()
    for H,(l,r) in coeff.items():
        assert 0<=r-l<=F('2e-30')
        a,b=data.get(H,(0,0))
        data[H]=a+l*P*10**6//1,b+ceil(r*P*10**6)
    width=max(b-a for a,b in data.values())
    assert len(cols)<65535
    def emit(H,i,x):
        k=zlib.crc32(H)%jo.NFILES
        assert len(H)<=14
        files[k].write(jo.fmt.pack(H.ljust(14,b'\xff'),i,x.to_bytes(16,'little',signed=True)))
    from contextlib import ExitStack
    print('terminal merged',len(data),'width',width,file=sys.stderr,flush=True)
    with ExitStack() as ctx:
        files=[ctx.enter_context((work/str(i)).open('xb',buffering=65536))for i in range(jo.NFILES)]
        for H,(l,r) in data.items():emit(H,len(cols),l)
        count=len(data)
        del data
        for i,h in enumerate(cols):
            d=c.column(h)
            if len(h)<=4:assert F(d.get(b'',0),c.B)==c.S.final(c.dec(h),())
            else:assert not d.get(b'',0)
            for H,b in d.items():emit(H,i,b*P//c.B)
            if i%100==0:c.vertex.cache_clear()
            if i%1000==999:print('columns',i+1,flush=True,file=sys.stderr)
        meta=dict(source_orbits=count,source_width=width,size=sum(fp.tell() for fp in files),
            controls=len(cols),inputs=len(coeff),nonzero=sum(bool(a or b)for a,b in coeff.values()))
        (work/'meta.json').write_bytes(json.dumps(meta,indent=1).encode())
    return meta
if __name__=='__main__':
    coeff,cols=selection()
    print(assemble(Path(sys.argv[1]),cols,coeff))
