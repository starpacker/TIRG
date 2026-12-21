from collect import *
def run(label,inbox,cutoff):
    i,inputs,count=info(label,inbox)
    grid=rule();out=np.zeros(3);stats=np.zeros(4,dtype='u8')
    head=(loc/'emit.h').read_text().split('static int emit(')[0]
    head=head.replace('byte a[8];','byte a[9];').replace('return ((U)n<<56)|best;','return best;')
    source='#include "'+(insert/'terminal.c').as_posix()+'"\n'+head+(loc/'ninth.h').read_text()
    with compiled(i,source)as(api,tmp):
        api.rank9.argtypes=[ct.c_int]+[ct.c_void_p]*3+[ct.c_double,ct.c_void_p,ct.c_void_p]
        files=(ct.c_char_p*256)(*(os.fsencode(tmp/str(j))for j in range(256)))
        n=api.rank9(len(f.stab((i,))),grid.ctypes.data,files,inputs,cutoff,out.ctypes.data,stats.ctypes.data)
        assert not n,n
    nrefs=read(label+'9')[0]['rows'][7]
    assert sum(stats[:2])==nrefs*7
    np.testing.assert_allclose(np.sqrt(out[0]),read('energy')[label][9],rtol=5e-7)
    first,fee,signed=np.sqrt(out)
    return dict(label=label,cut=cutoff,stats=stats.tolist(),old=first,fee=fee,signed=signed,upper=fee+signed)
if __name__=='__main__':
    for s in sys.argv[2]:
        z=run(s,Path(sys.argv[1]),1e-7)
        print(z,flush=True)
        name=loc/('ninth_'+s+'.json')
        if '--write'in sys.argv:
            with name.open('x',encoding='ascii')as g:json.dump(z,g,indent=1);g.write('\n')
        else:assert z==json.loads(name.read_bytes())
