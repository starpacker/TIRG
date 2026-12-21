"""All ranks of the leading second Hodge residual, no discarded momenta."""
from pathlib import Path
import sys,ctypes as ct,struct,tempfile,os,subprocess
from contextlib import contextmanager
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hodge_second'))
from forms import *
import four,mass
from itertools import combinations_with_replacement as cw
scale=1<<52
def ir(v):
    assert isinstance(v,(int,F)) and abs(v)<=4
    return round(v*scale)
def entries():
    out=bytearray()
    for W,size in reps():
        p,A,l=slots(W);d=len(W)-1
        C=hd.e0 if d==0 else hd.e1 if d==1 else hd.sym(tuple(sorted(hd.K[x]for x in W)))if d==2 else F(-1,6) if d==3 else 0
        T=[0]*50
        for i,u in enumerate(W):
            for j,v in enumerate(W):
                if i==j:continue
                T[5*i+j]=ir(d*(A[u]-A[v])/l)
                if d==2:T[25+5*i+j]=ir(hd.h(v,neg(u)))
        out+=struct.pack('<B5s2x52q',d+1,bytes(index[i]for i in W),ir(p),ir(C),*T)
    assert len(out)==11592*424
    return bytes(out)
lab=list(cw(range(19),3))
assert len(lab)<2048
def encode(v):return v[0]*4096+v[1]*64+v[2]
def generate():
    ids=[-1]*170001
    for i,h in enumerate(lab):
        for r in permutations(h):
            for s in product((-1,1),repeat=3):
                key=85000+encode([x*y for x,y in zip(r,s)])
                assert ids[key] in (-1,i)
                ids[key]=i
    return ids
def ip(w):
    a=list(w)
    return struct.pack('<%di'%len(a),*a)
@contextmanager
def library():
    with tempfile.TemporaryDirectory(prefix='tirg-hodgeres-')as td:
        p=Path(td);lib=p/('res.dll' if os.name=='nt'else'res.so')
        zig=p.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(base/'product.c'),'-o',str(lib)],cwd=td,check=True)
        obj=ct.CDLL(str(lib));v=ct.c_void_p;t=ct.c_int
        obj.init.argtypes=[v]*3;obj.run.argtypes=[t,v,v]
        obj.prepare.argtypes=[t,v,v];obj.inspect.argtypes=[t,v,t,v]
        assert not obj.init(ip(encode(h)for h in vectors),ip(int(500*hd.q[h])for h in vectors),b''.join(g[:123]for g in group))
        try:
            r=obj.prepare(11592,entries(),ip(generate()))
            assert not r,r
            yield obj
        finally:
            obj.release()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(obj._handle)
def collect():
    data=[];nrows=[];stats=read('density_phase_audit/counts')
    with library()as lib:
        for d in range(7):
            buf=ct.create_string_buffer(7*2048*16);counts=(ct.c_int64*2)()
            rc=lib.run(d+1,buf,counts)
            assert rc==0,rc
            assert counts[:]==[stats[t][d+1] for t in ['orbit','oriented']]
            a=buf.raw;rows=[];totals=[]
            for j in range(d+1):
                row=[];t=0
                for i,h in enumerate(lab):
                    offset=(2048*j+i)*16
                    m=int.from_bytes(a[offset:offset+16],'little',signed=True)
                    assert m>=0
                    if m:row.append([list(h),m,mass.orbits(h)])
                    t+=m
                totals.append(F(t,comb(d,j)*scale**2))
                rows.append(row)
            assert len(set(totals))==1
            data.append(rows);nrows.append(counts[:])
            print(d,counts[:],float(fac(d)*totals[0]),file=sys.stderr,flush=True)
    return dict(counts=nrows,bins=data,scale=scale)
def evaluate(data):
    N={tuple(p):n for b in data['bins']for row in b for p,m,n in row}
    B=[[{tuple(p):F(m,n*comb(d,j)*data['scale']**2)for p,m,n in row}for j,row in enumerate(b)]
       for d,b in enumerate(data['bins'])]
    g=[fac(d)*b[0][hd.O]for d,b in enumerate(B)]
    g2=sum(g);v=four.fourth(B,N)
    assert v[0]>=g2*g2
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    u2=g2+sig*ur(sum(v[1:]))
    prev=read('density_hodge_second/checked')
    extra=F(prev['P']['L4'])*F(prev['K']['L4'])*ur(F(1,2))
    return dict(gaussian2=fmt(g2),energy=[fmt(a)for a in g],variance=[fmt(x,27)for x in v[1:]],
              mu2=fmt(u2),rms=fmt(ur(u2)),PK=fmt(extra),Q=fmt(ur(u2)+extra))
if __name__=='__main__':
    data=collect()if '--bins' in sys.argv else read('density_hodge_product/bins')
    out=evaluate(data)
    print(json.dumps(out,indent=1))
    for n,body in [('bins',data),('checked',out)]:
        dst=base/(n+'.json')
        if '--store'in sys.argv:
            with dst.open('x',encoding='ascii')as f:json.dump(body,f,indent=1);f.write('\n')
        else:assert body==json.loads(dst.read_bytes())
