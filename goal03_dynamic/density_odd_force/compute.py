"""Signed exact interval transfer for D, D-2U and their two-operator difference."""
from pathlib import Path
import sys,types,time
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'density_phase_force'))
import rates,packet
from packet import *
target=(a,d,t)
plus,minus,difference=3,1,2
part={'reverse':[(minus,minus)],'direct':[(plus,plus)],
      'odd':[(minus,difference),(difference,plus)]} # inner,outer
def quadratic(x,i,j,mode):
    assert mode in (plus,minus,difference)
    b=F(5*(K[i]+K[j]-K[x])-206,500)
    u=F((K[i]-K[x])*c.q[i]+(K[j]-K[x])*c.q[j],25*(c.q[i]+c.q[j]+c.q[x]))
    return b if mode==plus else b-u if mode==minus else u
@cache
def raw(k,mode):
    out={}
    for l in range(4):
        if mode==difference and l!=2:continue
        if l==2:
            for H,m in c.replacement(c.w[k],2):
                i,j=H
                v=quadratic(k,i,j,mode)*m
                if v:out[H]=v
        else:
            for H,v in c.vertex(k,b'',l):
                if v:out[H]=F(v,c.B)
    return out
@cache
def factors(i,C,mode):
    l=len(C)
    inv=prod(F(500,c.q[y])for y in C)
    elem=[]
    for k in range(4-l):
        d=k+l
        if mode==difference and d!=2:continue
        x=inv*F(fac(d),fac(k));u=1;v=0
        if d==2:
            if k==2:
                u=i;v=mode
            else:
                h=tuple(122-y for y in C)
                if k==1:
                    z=c.ix.get(c.w[i]+sum(c.w[y]for y in C))
                    if z is None:continue
                    h=h+(z,)
                x*=quadratic(i,*h,mode)
        elif d<2:x*=(c.S.bias,c.S.lin)[d]
        else:x/=-6
        if x:elem.append((k,x,u,v))
    return elem
@cache
def templates(idx,tag):
    # All contributions with equal rate and the same residual kernel may be added exactly.
    group=Counter()
    for inner,outer in part[tag]:
        for H,x in raw(target[idx],inner).items():
            for i,n in Counter(H).items():
                R=H.replace(bytes([i]),b'',1)
                for l in range(1+len(R)):
                    for C,m in Counter(bytes(R[j]for j in p)for p in combinations(range(len(R)),l)).items():
                        A=R
                        for y in C:A=A.replace(bytes([y]),b'',1)
                        for k,b,u,v in factors(i,C,outer):
                            group[c.rate(H),A,k,u,v]+=x*b*n*m*S
    return tuple((lam,A,k,u,v,y)for (lam,A,k,u,v),y in group.items()if y)
def package(idx,tag,start,end):
    data=bytearray()
    for lam,A,k,u,v,x in templates(idx,tag):
        l=x*decay(lam,end)[0];r=x*decay(lam,start)[1]
        data.extend(fmt.pack(len(A),k,A,u,v,min(l,r)//1,ceil(max(l,r))))
    return data
def adapt(fn,**patch):
    assert not fn.__closure__ and set(patch)<=set(fn.__code__.co_names)
    return types.FunctionType(fn.__code__,dict(fn.__globals__,**patch),fn.__name__,fn.__defaults__)
def bound(idx,tag):
    build=lambda dummy,l,r:package(idx,tag,l,r)
    coll=adapt(rates.collect,t=target[idx],package=build)
    return adapt(rates.run,collect=coll),coll
def compiled(tmp,check=False):
    txt=(packet.here/'wick.c').read_text()
    a="""int factor=(r->u+r->v*v.delta)*v.m;"""
    b="""int factor=v.m,divider=1;
                if(r->v){
                    CHECK(r->k==2 && 0<=r->u && r->u<123 && r->v>=1 && r->v<=3);
                    int x=r->u,i=v.h[0],j=v.h[1],Q=q[i]+q[j]+q[x];
                    int d=(5*(K[i]+K[j]-K[x])-206)*Q;
                    int twice=20*((K[i]-K[x])*q[i]+(K[j]-K[x])*q[j]);
                    factor*=r->v==1?d-twice:r->v==2?twice:d;
                    divider=500*Q;
                } else CHECK(r->u==1);"""
    a1="""Big lo=(Big)z->lo+(Big)factor*(factor>0?r->lo:r->hi);
                Big hi=(Big)z->hi+(Big)factor*(factor>0?r->hi:r->lo);"""
    b1="""Big L=(Big)factor*(factor>0?r->lo:r->hi);
                Big R=(Big)factor*(factor>0?r->hi:r->lo);
                Big lo=(Big)z->lo+(L-(L<0?divider-1:0))/divider;
                Big hi=(Big)z->hi+(R+(R>0?divider-1:0))/divider;"""
    assert txt.count(a)==txt.count(a1)==1
    (Path(tmp)/'wick.c').write_text(txt.replace(a,b).replace(a1,b1))
    return adapt(rates.compile_at,here=Path(tmp))(tmp,check)
def task(api,n=8):
    data={}
    for idx in range(3):
        k=K[target[idx]]
        existing=json.loads((dest.parent/'density_tri_force'/f'k{k}.json').read_bytes())
        assert existing['n']==8 and sum(j*j for j in existing['mode'])*9==k
        vals=[]
        for j in range(n):
            row={'direct':existing['table'][j]['F']}
            for tag in ('reverse','odd'):
                run,coll=bound(idx,tag)
                row[tag]=run(api,'F',F(j,8),F(j+1,8))
            print(k,j,{tag:(v['mu'],v['mu4'])for tag,v in row.items()},flush=True)
            vals.append(row)
        data[str(k)]=vals
        templates.cache_clear()
    return data
if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tirg-odd-')as d0:
        api=compiled(d0)
        try:result=task(api,1 if '--pilot'in sys.argv else 8)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    if '--pilot'not in sys.argv:
        if '--store'in sys.argv:
            with (dest/'checked.json').open('x')as f:json.dump(result,f,indent=1);f.write('\n')
        else:assert result==json.loads((dest/'checked.json').read_bytes())
