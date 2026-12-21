"""Recompute grouped two- and three-birth channels and retain their largest F rows."""
import os,sys,json,tempfile
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
loc=Path(__file__).resolve().parent
insert=loc.parent/'density_insert'
sys.path.insert(0,str(insert))
from pure import info,rule,ct,np,contextmanager,subprocess,f,idx,q,sym,digest
def read(k):return json.loads((insert/(k+'.json')).read_bytes())
def kernel():
    c=(insert/'pairs.c').read_text()
    c=c[:c.index('static int reduce(')]
    c=c.replace('#include "terminal.c"','#include "'+(insert/'terminal.c').as_posix()+'"')
    c=c.replace('NPART=64,LIMIT=1048576,BUFF=2048','NPART=128,LIMIT=524288,BUFF=512')
    c=c.replace('hashkey(key)>>58','hashkey(key)>>57')
    c=c.replace('r->key=(key<<1)|t;', 'r->key=(key<<1)|((U)(t==2)<<61)|(t==1);')
    c=c.replace('if(m<3)return 0;','if(m<4)return 0;')
    c=c.replace('if(m<=6){','''if(m>=4&&m<=6){
            Record*p=post(a,m-1,2);REQUIRE(p);
            memcpy(p->coef,c[j],sizeof(c[j]));
        }
        if(m>=5&&m<=7){''')
    c=c.replace('if(m<4)continue;', 'if(m<6)continue;')
    return c+(loc/'collect.h').read_text()
@contextmanager
def compiled(i,source):
    with tempfile.TemporaryDirectory(prefix='tirg-project-')as tmp:
        w=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        src=w/'run.c'
        t=(insert/'terminal.c').read_text()
        g=(insert/'insert.c').read_text().replace('#include "../density_full_mark/gradient.c"','#include "'+(insert.parent/'density_full_mark/gradient.c').as_posix()+'"').replace('return begin();','return 0;')
        t=t.replace('#include "insert.c"',g)
        source=source.replace('#include "'+(insert/'terminal.c').as_posix()+'"',t)
        src.write_bytes(source.encode('utf8'))
        file=w/('run.dll'if os.name=='nt'else 'run.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(src),'-o',str(file)],cwd=w,check=True)
        a=ct.CDLL(str(file))
        p=ct.c_void_p;j=ct.c_int
        a.init.argtypes=[p]*3
        a.newroot.argtypes=[j,p,j]
        codes=(f.ix.astype('i4')@np.array([1,64,4096],'i4')).astype('i4')
        qs=(q//2).astype('i4')
        assert not a.init(codes.ctypes.data,qs.ctypes.data,sym.ctypes.data)
        grp=sym[list(f.stab((i,)))]
        assert not a.newroot(idx[i],grp.ctypes.data,len(grp))
        try:yield a,w
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(a._handle)
def collect(label,dest,save):
    i,files,count=info(label,dest)
    refs=read('pairs_'+label)
    pure=read('pure_'+label)
    W=rule()
    out=np.zeros((3,2,25,2));stats=np.zeros(out.shape,'u8')
    with compiled(i,kernel())as (api,w):
        paths=(ct.c_char_p*128)(*(os.fsencode(w/str(i))for i in range(128)))
        api.build0.argtypes=[ct.c_void_p]*5+[ct.c_char_p]
        n=api.build0(files,W.ctypes.data,out.ctypes.data,stats.ctypes.data,paths,os.fsencode(save))
        assert n==count,n
    for m in (6,7,8):
        for r in (2,3):
            v=out[m-6,r-2,:,0].sum()**.5
            original=sum(c for b,t,_,_,c in pure['bins']if t==m and b==r)**.5
            y=refs['norm'][m][2]if m<8 and r==2 else original
            print(label,m,r,v,y,'rows',stats[m-6,r-2,:,0].sum(),flush=True)
            np.testing.assert_allclose(v,y,rtol=1e-7,atol=1e-12)
    print('candidates',flush=True)
    for k in range(6,16,2):
        print(k,np.sqrt(out[:,:,k+1:,0].sum(axis=2)),stats[:,:,:k+1,1].sum(axis=2),flush=True)
    return dict(label=label,sha256=digest(save),energy=out.tolist(),counts=stats.tolist())
if __name__=='__main__':
    for s in sys.argv[3]:
        out=collect(s,Path(sys.argv[1]),Path(sys.argv[2])/(s+'rows'))
        name=loc/('collect_'+s+'.json')
        if '--write' in sys.argv:
            with name.open('x',encoding='ascii')as g:json.dump(out,g,separators=(',',':'));g.write('\n')
        elif name.exists():assert out==json.loads(name.read_bytes())
