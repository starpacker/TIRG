"""Energy reallocation. Bound the shared scalar and the 7959 entries of B*g."""
from pathlib import Path
import sys,json,gzip
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_extra_freq'))
import project as p
from project import r,F,np,b,eta,struct
from math import isqrt
k=F('.357')
ell=1-eta-k
L=10**18
def core(work,band):
    h,g,l,a,w=r.low()
    v,j,t,s=[F(i,10**12)for i in r.read('density_hist_radius/357')['point']]
    one=list(p.raw1())
    y=vv=0
    c0=b*s*s
    tab={}
    for H,x,z,wt,o in zip(h,l,a,w,one,strict=True):
        nu=F(r.c.rate(H),500)
        if 0<nu<144:vv+=x*x/(nu*wt)
        if z:
            c0+=(t*t*(z*z*(b-(1-eta)*nu)-z*x)+t*s*(2*b*z*int(not H)-z*o)-t*z*x)/wt
            d=abs(nu-144)if H else F('2.88')
            value=isqrt((d*L*L*z*z/wt)//1)
            tab[r.encoded(H).ljust(16,b'\0')]=value if z>0 else -value
    for n,rows in r.read('density_adjoint4/fixed')['hist'].items():
        for a0,u,v in rows:
            nu=F(1487*int(n),500)+9*a0
            if nu<144:vv+=F(u,10**24)/nu
    # The multiplier change is negative, hence C requires a lower bound.
    c=c0+j*j*vv/(4*ell)
    totals=[0]*7959;eps=totals.copy()
    count=0
    for i in range(128):
        for key,x,m in struct.iter_unpack('<16sqq',(band/f'p{i}').read_bytes()):
            if key not in tab:continue
            q=abs(x)-1
            totals[q]+=tab[key]*m
            eps[q]+=abs(tab[key])+abs(m)+1
            count+=1
    obj=dict(C=str(F((c*10**24)//1,10**24)),polar=str(F((c0*10**24)//1,10**24)),touch=count,
             grid=L,tg=totals,error=eps)
    print(obj['C'],obj['polar'],count,flush=True)
    path=work/'polar.json.gz'
    if path.is_file():assert json.loads(gzip.decompress(path.read_bytes()))==obj
    else:
        with path.open('xb')as f:f.write(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':core(*map(Path,sys.argv[1:3]))
