"""Hold out the exact fifth output for a direct independent marked comparison."""
from collect import *
def replay(label,inbox):
    i,files,count=info(label,inbox)
    W=rule()
    old=kernel()
    def change(x,y):
        nonlocal old
        assert old.count(x)==1,(x,old.count(x))
        old=old.replace(x,y)
    change('if(m<4)return 0;', 'if(m<3||m>5)return 0;')
    change('m>=4&&m<=6','m==3')
    change('m>=5&&m<=7','m==4')
    change('if(m<6)continue;','if(m!=5)continue;')
    change('n>=6&&n<=8','n==5')
    change('((n-6)*2+r-2)','(r-2)')
    change('if(t<=16)','if(t<=24)')
    with tempfile.TemporaryDirectory(prefix='mark-test-')as temp:
        dest=Path(temp)/'rows'
        energy=np.zeros((2,25,2));stats=np.zeros(energy.shape,'u8')
        with compiled(i,old)as (api,w):
            paths=(ct.c_char_p*128)(*(os.fsencode(w/str(i))for i in range(128)))
            api.build0.argtypes=[ct.c_void_p]*5+[ct.c_char_p]
            n=api.build0(files,W.ctypes.data,energy.ctypes.data,stats.ctypes.data,paths,os.fsencode(dest))
            assert n==count,n
        old='#include "'+(insert/'terminal.c').as_posix()+'"\n'+(loc/'emit.h').read_text()
        change('if((y.key>>56)==6)','if((y.key>>56)==5)')
        assert old.count('m>=6&&m<=8')==2
        old=old.replace('m>=6&&m<=8','m==5').replace('m-6','m-5')
        out=np.zeros(9);table=np.zeros(10,dtype='u8');cut=np.zeros(6)
        with compiled(i,old)as(api,tmp):
            api.complete.argtypes=[ct.c_int]+[ct.c_void_p]*2+[ct.c_char_p]*2+[ct.c_void_p]*3
            paths=(ct.c_char_p*256)(*(os.fsencode(tmp/str(j))for j in range(256)))
            code=api.complete(len(f.stab((i,))),W.ctypes.data,paths,os.fsencode(dest),os.fsencode(inbox/(label+'small')),
                              cut.ctypes.data,out.ctypes.data,table.ctypes.data)
            assert not code,code
        n,v=read('actual_'+label)['norm']['5']
        oldnorm=np.sqrt(out[0]);assert int(n)==int(table[0])
        np.testing.assert_allclose(oldnorm,v,rtol=5e-9)
        return dict(symbol=label,lines=n,expected=v,recomputed=oldnorm,difference=oldnorm-v)
if __name__=='__main__':
    out=replay('d',Path(sys.argv[1]))
    print(out)
    p=loc/'test.json'
    if '--write'in sys.argv:
        with p.open('x',encoding='ascii')as g:json.dump(out,g,indent=1);g.write('\n')
    else:np.testing.assert_allclose(out['recomputed'],json.loads(p.read_bytes())['recomputed'],rtol=1e-9)
