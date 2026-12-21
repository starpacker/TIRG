"""Low OU frequencies of powers, obtained by reversing every admissible split."""
import sys,struct
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_six'))
from solve import np,ct,os,contextmanager,tempfile,subprocess,inputs,M,product,permutations,time,F,prod,S,json
from collections import Counter
import math
maps=[bytes(M.idx[tuple(sign[j]*z[p[j]]for j in range(3))]for z in M.K)
      for p in permutations(range(3))for sign in product((1,-1),repeat=3)]
transform=[bytes.maketrans(bytes(range(123)),m)for m in maps]
submaps=b''.join(maps[8*i+j]for i in range(6)for j in (0,2))
assert len(submaps)==12*123
Q=[sum(i*i for i in h)for h in M.K]
def power(h):return sum(Q[i]for i in h)
def orbit(h):
    return {bytes(sorted(h.translate(m)))for m in transform}
def targets(space):
    words=set()
    for i in range(128):
        rows=np.fromfile(space/f'p{i}',dtype=[('key','16u1'),('i','i8'),('v','i8')])
        for raw in np.unique(rows['key'][rows['i']>0].copy().view('V16')).tolist():
            h=bytes(sorted(bytes([61])*raw[0]+bytes(j-1 for j in raw[1:]if j)))
            if 7<=len(h)<=12:words.add(h)
    counts=Counter(map(len,words))
    assert counts[7]==563 and counts[8]==712
    print(counts,flush=True)
    return sorted(words,key=lambda h:(len(h),h))
@contextmanager
def module():
    with tempfile.TemporaryDirectory(prefix='history-eight-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('retro.dll'if os.name=='nt'else'retro.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(base/'reverse.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        lib.contract.argtypes=[ct.c_int]+[ct.c_void_p]*8
        lib.contract.restype=ct.c_int
        try:yield lib
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
def solve(api,words,data):
    a,b=data
    assert len(a)==len(b)==7 and all(np.array_equal(x[0],y[0])for x,y in zip(a,b))
    N=np.array([len(h)for h,x,r in a],np.int32)
    H=(ct.c_void_p*7)(*(h.ctypes.data for h,x,r in a))
    V,E=[(ct.c_void_p*14)(*(z[i].ctypes.data for z in a+b))for i in (1,2)]
    out=np.zeros((len(words),2,3,2),np.uint64)
    mom=np.array([1024*a+32*b+c for a,b,c in M.K],dtype=np.int32)
    raw=b''.join((bytes([len(h)])+h).ljust(13,b'\0')for h in words)
    assert not api.contract(len(words),raw,submaps,mom.ctypes.data,N.ctypes.data,H,V,E,out.ctypes.data)
    return out
def parse(words,out):
    result={tag:[]for tag in ('plus','minus')}
    for h,row in zip(words,out):
        w=orbit(h)
        l=len(w)
        assert min(w)==h and not 48%l and not any(map(sum,zip(*(M.K[x]for x in h))))
        for tag,v in zip(result,row):
            entries=[]
            for x in v:
                c=int.from_bytes(x.tobytes(),'little',signed=True)*l
                assert c%12==0
                entries.append(c//12)
            value,error,ab=entries
            assert error>=0 and ab>=0
            result[tag].append([h.hex(),l,*entries])
    return result
def masses(rows):
    tags=Counter();absolute=Counter()
    for H,n,v,e,a in rows:
        h=bytes.fromhex(H)
        key=len(h),power(h)
        scale=(48//n)*M.fact(h)
        tags[key]+=scale*(abs(v)+e)**2
        absolute[key]+=scale*a*a
    return tags,absolute
def test7(cam,tag,m):
    prev=json.loads((base.parent/'density_hist_seven'/(cam+'.json')).read_bytes())
    for j in range(7):
        assert prev[tag]['nums'][j]==m[7,2*j],(cam,tag,j,prev[tag]['nums'][j],m[7,2*j])
def run(api,h,cam):
    start=time.process_time()
    data=[list(inputs(cam,i))for i in (1,-1)]
    out=parse(h,solve(api,h,data))
    for tag,v in out.items():
        c,a=masses(v)
        test7(cam,tag,c)
        for n in range(7,13):
            print(cam,tag,n,sum(x for (d,i),x in c.items()if d==n)/(3*S**4),
                sum(x for (d,i),x in a.items()if d==n)/(3*S**4),flush=True)
    f=base/(cam+'.json')
    if f.exists():assert json.loads(f.read_bytes())==out
    else:
        with f.open('x')as w:
            json.dump(out,w,separators=(',',':'));w.write('\n')
    print('CPU',time.process_time()-start,flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:
        h=targets(Path(sys.argv[1]))
    else:
        assert (base/'A.json').exists()
        h=[bytes.fromhex(k[0])for k in json.loads((base/'A.json').read_bytes())['plus']]
    assert all(1487*len(k)+4500*power(k)<72000 for k in h)
    with module()as api:
        for cam in 'AB':run(api,h,cam)
