"""Frozen static Gaussian replica records, one integer pair per shared-visible group."""
from core import Engine,table,base,gcc,ct,q,angles
import numpy as np
import sys,json,hashlib,zlib,tempfile,struct,time,concurrent.futures,os
M=64
BLOCK=512
B=128
TAG=276305137153144333613872820648778279521
CODE=['loss.py','group.c','core.py','pilot.py','field.c','../density_steady_exc/jet.h',
      '../density_mh_gate/space.h','../density_mh_gate/space.py','../density_stationary_lsi/bins.json','PLAN.md']
def sha(x):return hashlib.sha256(x).hexdigest()
def hashes():
    data={k:sha((base/k).read_bytes().replace(b'\r\n',b'\n'))for k in CODE}
    for arm in (0,1):data[str(arm)]=sha(table(arm))
    return data
class Replica:
    def __init__(self):
        self.d,self.clean=gcc(base/'group.c')
        self.d.group.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
        self.d.group.restype=None
        self.tables=[table(a)for a in (0,1)]
    def do(self,arm,k):
        g=np.random.Generator(np.random.PCG64(np.random.SeedSequence([TAG,arm,k])))
        z=g.standard_normal((BLOCK*M,123))/np.sqrt(q)
        cam,hid=list(angles())[arm]
        z[:,cam]=np.repeat(z[::M,cam],M,axis=0)
        out=np.empty((BLOCK,2))
        self.d.group(self.tables[arm],BLOCK,z.ctypes.data,out.ctypes.data)
        assert np.all(np.isfinite(out)) and np.all(out>=0)and out.max()<50
        return np.floor(out*(1<<24)).astype('<u4').tobytes()
def records(arm):
    data=zlib.decompress((base/('replica%d.z'%arm)).read_bytes())
    assert len(data)==8*B*BLOCK
    hashes=json.loads((base/'records.json').read_bytes())[arm]
    for b in range(B):assert sha(data[BLOCK*8*b:BLOCK*8*(b+1)])==hashes[b]
    return np.frombuffer(data,dtype='<u4').reshape(B*BLOCK,2)
def main(args):
    f=base/'design.json'
    if args[0]=='seal':
        with f.open('xb')as fp:fp.write((json.dumps(hashes(),indent=1)+'\n').encode())
        return
    assert json.loads(f.read_bytes())==hashes()
    if args[0]=='read':
        for a in [0,1]:print(a,records(a).mean(0)/(1<<24))
        return
    d=Replica()
    if args[0]=='check':
        for a in [0,1]:
            z=records(a).reshape(B,-1)
            for k in [0,61,B-1]:
                assert z[k].tobytes()==d.do(a,k)
                print('matched',a,k)
    else:
        assert args[0] in ('run','replay')
        work=Path(args[1]).resolve()
        work.mkdir(parents=True,exist_ok=True)
        def one(pair):
            arm,k=pair
            p=work/('%d%04d.bin'%(arm,k))
            if p.exists():return p.read_bytes()
            v=d.do(arm,k)
            q=p.with_suffix('.tmp')
            q.write_bytes(v)
            os.replace(q,p)
            return v
        t=time.time()
        meta=[]
        for a in (0,1):
            data=[]
            with concurrent.futures.ThreadPoolExecutor(int(args[2]))as exe:
                for i,v in enumerate(exe.map(one,[(a,k)for k in range(B)])):
                    assert len(v)==8*BLOCK
                    data.append(v)
                    if i%16==15:print(a,i,round(time.time()-t,1),flush=True)
            p=base/('replica%d.z'%a)
            body=b''.join(data)
            if args[0]=='run' and not p.exists():
                with p.open('xb')as fp:fp.write(zlib.compress(body,9))
            assert zlib.decompress(p.read_bytes())==body
            meta.append(list(map(sha,data)))
        p=base/'records.json'
        if args[0]=='run' and not p.exists():
            with p.open('xb')as fp:fp.write((json.dumps(meta,indent=1)+'\n').encode())
        assert json.loads(p.read_bytes())==meta
    d.clean()
if __name__=='__main__':
    assert __debug__
    main(sys.argv[1:])
