"""Deterministic labelled tests of all vertex types and the spectator inner product."""
from dual import here,upper,Q,fac,root
import sys,struct,tempfile,subprocess,ctypes as ct,os,json
from itertools import product,permutations,combinations
from collections import Counter,defaultdict
from functools import cache
from math import prod,lcm
P=here.parent/'density_full_drift'
dot=lambda a,b:sum(i*j for i,j in zip(a,b))
V=[x for x in product(range(-3,4),repeat=3) if dot(x,x)<=9]
idx={x:i for i,x in enumerate(V)}
s=[1487+4500*dot(x,x)for x in V]
q=[Q(v,500)for v in s]
cov=[1/v for v in q]
a=idx[1,0,0];b=idx[1,1,0];c=idx[1,2,0];d=idx[0,-1,0];o=61
G=[bytes(idx[tuple(k[i]*z for i,z in zip(p,sign))]for k in V)
    for p in permutations(range(3))for sign in product([-1,1],repeat=3)]
assert len(set(G))==48
GT=[g.ljust(256,b"\xff")for g in G]
def orbit(w):return set(bytes(sorted(w.translate(g)))for g in GT)
@cache
def canon(w):return min(orbit(w))
def tag(w):return (len(w)<<56)+sum(j*128**k for k,j in enumerate(w[::-1]))
def vector(w):return tuple(sum(V[j][i]for j in w)for i in range(3))
def fields():
    u=[(o,),(o,o),(a,122-a),(a,122-b,122-d),(a,c,122-b,122-b),
       (a,122-a,*([o]*3)),(a,b,c,122-a,122-b,122-c),
       (a,122-a,*([o]*5)),(o,)*7,(a,c,122-b,122-b,o,o,o),
       (b,d,122-a,*([o]*5)),(o,)*8,(a,122-a,b,122-b,b,122-b,d,122-d)]
    for j,v in enumerate(u):
        w=canon(bytes(v))
        assert vector(w)==(0,0,0)
        base=7-j
        early=tuple(3*(i+1)%7-j for i in range(len(w)))
        static=2*(j%3)-1 if len(w)>=6 else 0
        t=struct.pack('<Q10d',tag(w),base,*early,*([0]*(8-len(w))),static)
        yield t,w,[base-e for e in early],static
@cache
def fresh(n,k):
    if not n:return [()]if not any(k)else []
    result=[]
    for labels in product(range(123),repeat=n-1):
        j=idx.get(tuple(a-b for a,b in zip(k,vector(labels))))
        if j is not None:result.append((*labels,j))
    return result
beta=Q('.824')
b0=-beta-beta**3/6+sum((Q('.18')*dot(x,x)-beta/2)*v for x,v in zip(V,cov))
b1=Q('1.974')-beta**2/2-sum(cov)/2
def b2(i,j):return -Q(270*dot(V[i],V[j])+618,1500)
def reference():
    # All ordered surviving tuples. Sum labelled contraction sets independently of C.
    L=lcm(*s)
    B=lcm(1500,b0.denominator,b1.denominator)
    inv=[500*L//v for v in s]
    total=defaultdict(int);live=defaultdict(int)
    hits=Counter()
    for _,w,u,z in fields():
        for j,x in enumerate(w):
            rem=w[:j]+w[j+1:]
            for l in range(min(3,len(rem))+1):
                for I in combinations(range(len(rem)),l):
                    C=tuple(rem[k]for k in I)
                    U=bytes(y for k,y in enumerate(rem)if k not in I)
                    p=vector((x,*C))
                    v=prod(inv[k]for k in C)*L**(3-l)
                    for r in range(4-l):
                        if len(U)+r>7:continue
                        d0=l+r
                        factor=v*(fac(d0)//fac(r))
                        for t in fresh(r,p):
                            if d0==3:b=-B//6
                            elif d0==2:
                                y,k=(*(122-i for i in C),*t)
                                b=-(270*dot(V[y],V[k])+618)*(B//1500)
                            else:b=int((b0 if d0==0 else b1)*B)
                            h=bytes(sorted((*U,*t)))
                            hits[l+1,r]+=1
                            live[h]+=b*factor*u[j]
                            total[h]+=b*factor*(u[j]+z)
    def project(src):
        raw=Counter()
        for h,value in src.items():raw[tag(canon(h))]+=value
        return {k:Q(x,B*L**3)for k,x in raw.items()}
    assert len(hits)==10
    return project(live),project(total),{f'{j},{k}':v for (j,k),v in sorted(hits.items())}

@cache
def variance(w):return prod(fac(k)for k in Counter(w).values())*prod(cov[i]for i in w)
def spectators():
    # Keep every oriented six-word separately, and both orders of each pair.
    pu,pv=Counter(),Counter()
    diag=Q()
    for _,w,u,z in fields():
        n=len(w)
        if n<7:continue
        if n==8:
            diag+=b1**2*sum(x+z for x in u)**2*variance(w)/(len(orbit(w))*sum(q[i]for i in w))
        for i,x in enumerate(w):
            for j in ([None]if n==7 else range(8)):
                if i==j:continue
                r=bytes(k for m,k in enumerate(w)if m!=i and m!=j)
                images=orbit(r)
                for F in images:
                    if n==7:pu[F]+=Q(u[i]+z,len(images))
                    else:pv[F]-=Q(u[i]+z,2*len(images))*cov[w[j]]
    raw=[Q()for _ in range(4)]
    all_keys=set(pu)|set(pv)
    for F in sorted(all_keys):
        v=variance(F)*Q(fac(8),fac(6))
        p=tuple(-a for a in vector(F))
        for i,j in fresh(2,p):
            price=v*cov[i]*cov[j]/(sum(q[k]for k in F)+q[i]+q[j])
            a=pu[F]*b2(i,j)
            b=pv[F]
            for k,f in enumerate((a*a,b*b,a*b,(a+b)**2)):raw[k]+=price*f
    assert raw[2]!=0 and raw[0]+raw[1]+2*raw[2]==raw[3]
    return raw+[diag],len(set(map(canon,all_keys)))

def compare():
    data=b''.join(t for t,*_ in fields())
    assert len({w for _,w,*_ in fields()})==len(data)//88
    with tempfile.TemporaryDirectory(prefix='tirg-audit-')as tmp:
        from pathlib import Path
        job=Path(tmp)
        file=job/'source.bin';file.write_bytes(data)
        # Change hash capacity only for the tiny spectator test.
        code=(P/'lateral.c').read_text(encoding='ascii').replace('33554432','32768').replace('33554431','32767').replace('28500000','26000').replace('>>39','>>49')
        (job/'tiny.c').write_text(code,encoding='ascii')
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else [os.getenv('CC','cc')]
        lib=job/('api.dll'if os.name=='nt'else'api.so')
        subprocess.run([*cc,'-I',str(P),'-shared','-fPIC','-O3','tiny.c','-o',str(lib)],cwd=job,check=True)
        api=ct.CDLL(str(lib))
        ptr=ct.c_void_p;integer=ct.c_int
        try:
            api.init.argtypes=[ptr]*3
            api.start.argtypes=[ptr,integer,integer,ptr]
            api.export_table.argtypes=[ptr,integer]
            api.lateral.argtypes=[ptr,ptr]
            mom=(integer*123)(*(x+64*y+4096*z for x,y,z in V))
            assert api.init(mom,(integer*123)(*s),b''.join(G))==0
            visits=(ct.c_uint64*81)()
            n=api.start(os.fsencode(file),0,7,visits)
            assert n>0
            result=ct.create_string_buffer(32*n)
            assert api.export_table(result,n)==0
            vals=(ct.c_double*5)()
            length=api.lateral(os.fsencode(file),vals)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    live,total,hits=reference()
    computed={k:(Q(x),Q(y)) for k,x,y,z in struct.iter_unpack('<Q3d',result.raw)}
    assert computed.keys()==live.keys()==total.keys() and len(total)==n
    err=max(abs(computed[k][j]-v[k])for k in computed for j,v in enumerate([live,total]))
    sums,m=spectators()
    assert m==length
    delta=max(abs(Q(x)-y)for x,y in zip(vals,sums))
    assert err<Q('1e-10') and delta<Q('1e-10')
    return dict(fields=len(data)//88,vertices=hits,drive_tags=n,drive_error=upper(err),
                spectator_words=m,spectator_error=upper(delta),spectator_analytic=list(map(upper,sums)))

if __name__=='__main__':
    result=compare()
    print(json.dumps(result,indent=1))
    dest=here/'test.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as f:
            json.dump(result,f,indent=1);f.write('\n')
    elif dest.exists():
        prev=json.loads(dest.read_bytes())
        for k,v in prev.items():
            if not k.endswith('_error'):assert result[k]==v
