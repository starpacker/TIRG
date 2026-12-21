"""Signed inverse certificate. Include the weighted polarization before projecting."""
from low import *
import struct,tempfile,ctypes as ct
from contextlib import contextmanager
from certificate import read,up,root,T,json
weight=F('1.35')
k=F(read('density_current_delta/form2')['B_upper'])/288
alpha=(1-F('.6075'))/k-1
assert 0<alpha<F(1,4)
@contextmanager
def accelerated():
    s=(ce.base/'integer.c').read_text(encoding='utf8')
    def swap(src,dst):
        nonlocal s
        assert s.count(src)==1
        s=s.replace(src,dst)
    swap('#include "support.c"','#include "'+(ce.base/'support.c').as_posix()+'"')
    swap('static inline L eval(',(here/'polar.c').read_text(encoding='ascii')+'\nstatic inline L eval(')
    swap('*hits=m;\n    return y;', '*hits=m;\n    return y+extra(H,d);')
    with tempfile.TemporaryDirectory(prefix='tirg-polar-')as work:
        file=Path(work)/'amend.c'
        file.write_text(s,encoding='utf8')
        with ce.native(file)as api:yield api
def collect(space):
    h,g,l,a,w=ce.low()
    z,p,ng=low(h,g,a,w)
    old=(ce.k,ce.metric)
    ce.k=k
    ce.metric=lambda lam,x=alpha:old[1](lam,x)
    try:
        source=[x+weight*y for x,y in zip(l,p)]
        source[0]=F('-.55')
        vals,row=ce.small(h,source,a,w)
        with accelerated()as api:
            raw=ce.setup(api,h,g,vals)
            zlist=ce.expand({H:round(v*weight*10**15)for H,v in z.items()})
            data=b''.join(v.ljust(4,b'\0')+bytes([len(v)])for v,u in zlist)
            api.polar.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int]
            assert api.polar(data,struct.pack(f'<{len(zlist)}q',*(u for v,u in zlist)),len(zlist))==0
            hist={}
            for d in (6,7,8):
                pieces=[ce.high(api,g,raw,d,j)for j in {6:[2,3],7:[3],8:[4]}[d]]
                hist[str(d)]=[]
                for i,v in enumerate(zip(*pieces)):
                    lo=F(sum(a0 for a0,b0 in v),T*T);hi=F(sum(b0 for a0,b0 in v),T*T)
                    assert 0<=lo<=hi and (not i%2 or not hi)
                    lam=F(d*1487,500)+9*i
                    dd=ce.metric(lam)
                    row[d,'sum2']+=hi
                    row[d,'shifted']+=(lo if dd<0 else hi)/dd
                    if hi:hist[str(d)].append([i,int(lo*T*T),int(hi*T*T)])
            signed=ce.cross(api,space)
    finally:
        ce.k,ce.metric=old
    info={str(d):{key:up(row[d,key])for key in ('sum2','shifted')}for d in range(9)}
    q0=sum(row[d,'shifted']for d in range(9))
    return dict(k=str(k),alpha=str(alpha),weight=str(weight),constant=str(source[0]),Z0=up(z[b'']),gamma_P=up(p[0]),N_g=up(ng),table=info,direct=up(q0),hist=hist,**signed)
if __name__=='__main__':
    d=collect(Path(sys.argv[1]))
    print({t:d[t]for t in ['k','alpha','weight','constant','Z0','gamma_P','N_g','direct']})
    if '--store'in sys.argv:
        with (here/'fixed.json').open('x',encoding='ascii')as f:json.dump(d,f,separators=(',',':'));f.write('\n')
    else:assert d==read('density_mark_center/fixed')
