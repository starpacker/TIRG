"""Bound the full residual by one pass over packed signed integer columns."""
from choose import *
import struct
grid=10**46
pack=struct.Struct('=14s16s')
def load_control():
    cols,coeff=c.assemble_input()
    data=read('density_flow/directions')['current']['direction']
    assert len(cols)==len(data)==102
    control={h:floor_int(F(v)*U) for h,v in zip(cols,data)}
    for name,count in [('extra',240),('more',440)]:
        lst=json.loads((here/(name+'.json')).read_bytes())
        assert len(lst)==count
        for h,x in lst:
            H=bytes.fromhex(h)
            assert H not in control and H and len(H)<=12 and H==c.canon(H) and c.mom(H)==c.zero
            control[H]=int(x)
    return coeff,control
def packed(coeff,control):
    bins=[bytearray() for _ in range(64)]
    def emit(h,x):
        assert len(h)<=14
        bins[hash(h)&63].extend(pack.pack(h.ljust(14,b'\xff'),x.to_bytes(16,'little',signed=True)))
    for H,(a,b) in coeff.items():
        assert H and F(0)<=b-a<=F('2e-30')
        emit(H,floor_int(a*U*10**6))
    for i,(h,x) in enumerate(control.items(),1):
        col=c.column(h)
        if len(h)<=4:
            assert F(col.get(b'',0),c.B)==c.S.final(c.dec(h),())
        else:assert col.get(b'',0)==0
        for H,b in col.items():emit(H,x*b//c.B)
        if i%100==0:
            c.vertex.cache_clear()
            assert sum(map(len,bins))<240000000
    return bins
def blocks(bins):
    while bins:
        buf=bins.pop()
        raw=defaultdict(int)
        for H,v in pack.iter_unpack(buf):
            raw[H.rstrip(b'\xff')]+=int.from_bytes(v,'little',signed=True)
        del buf
        yield raw
        del raw
def wickF(H):
    assert 1<=len(H)<=4
    if len(H)==1:return c.S.bias
    if len(H)==2:return c.S.lin/2
    if len(H)==4:return -F(1,24)
    K=[(c.q[i]-1487)//500 for i in H]
    m=c.S.m
    return sum((m+r)*(sum(K)-2*r) for r in K)/sum(m+r for r in K)/300-c.S.beta/6
def run(control_source=load_control):
    coeff,control=control_source()
    bins=packed(coeff,control)
    nbytes=sum(map(len,bins))
    e=len(control)+20
    n,nz,g=Counter(),Counter(),Counter()
    center,cross=F(),F()
    for row in blocks(bins):
        center+=F(row.pop(b'',0),U)
        for H,z in row.items():
            m=len(H)
            x=abs(z)+e
            q=prod(c.q[k] for k in H)
            num=x*x*c.mul(H)*500**m
            den=U*U*c.orbit(H)*q
            ds=c.rate(H)*den
            n[m]+=(grid*500*num+ds-1)//ds
            g[m]+=(grid*num+den-1)//den
            nz[m]+=1
            if m<=4:
                v=wickF(H)*F(factorial(m)*500**m,q*U)
                cross+=z*v-abs(v)*e
        del row
    h=j.root(F(sum(n.values()),grid))
    norm=j.root(F(sum(g.values()),grid))
    old=read('density_flow/threshold')['rows']['current']
    delta=F(old['partial'])
    assert delta==10**6*F(read('signed_caps/checked')['additional']['72']['partial_lower'])
    room=delta+center
    assert room>0
    cap=(room/h)**2
    form=read('density_form/checked')
    a=F('.74')
    assert a==F(form['a'][0])==F(form['a'][1])
    corrected=room+a*cross
    assert corrected>0
    eta=1-h*j.root(F(form['residual2_upper'][1]))/corrected
    return dict(unit='1e-6',fixed_orbits=len(coeff),controls=len(control),selected=len(control)-102,
        output_orbits_by_degree=dict(sorted(nz.items())),coefficient_units=U,error_units=e,
        packed_bytes=nbytes,merged_orbits=sum(nz.values()),
        center=[j.lower(center),j.upper(center+F(len(control),U))],sobolev=j.upper(h),
        rms=j.upper(norm),upper2_by_degree={p:j.upper(F(v,grid)) for p,v in sorted(n.items())},
        previous_cap=old['success_if_ZI_below'],partial_lower=j.lower(delta),
        margin_lower=j.lower(room),success_if_ZI_below=j.lower(cap),
        gamma_F_cross_lower=j.lower(cross),corrected_margin_lower=j.lower(corrected),
        eta_unweighted_strict_below=j.lower(eta),ZI_estimated=False,complete_sign=None)
if __name__=='__main__':print(json.dumps(run(),indent=1))
