from collect import *
def run(label,inbox,temp):
    i=next(k for k in f.root if f.abc[k]==label)
    inputs=temp/(label+'rows')
    original=json.loads((loc/('collect_'+label+'.json')).read_bytes())
    assert digest(inputs)==original['sha256']
    small=inbox/(label+'small')
    grid=rule()
    out=np.zeros(9);stats=np.zeros(10,dtype='u8')
    cut=np.array([1e-12,1e-13,1e-9,1e-7,1e-7,1e-6])
    ref=read('small_'+label)
    source='#include "'+(insert/'terminal.c').as_posix()+'"\n'+(loc/'emit.h').read_text()
    with compiled(i,source)as(api,tmp):
        api.complete.argtypes=[ct.c_int]+[ct.c_void_p]*2+[ct.c_char_p]*2+[ct.c_void_p]*3
        names=(ct.c_char_p*256)(*(os.fsencode(tmp/str(j))for j in range(256)))
        n=api.complete(len(f.stab((i,))),grid.ctypes.data,names,os.fsencode(inputs),os.fsencode(small),
                cut.ctypes.data,out.ctypes.data,stats.ctypes.data)
        assert not n,n
    money=out[3:].reshape(3,2)
    tail=np.array(original['energy'])[:,:,17:,0].sum(axis=2)
    fee=np.sqrt(money+tail).sum(axis=1)+np.array([0,ref['norm'][7],0])
    bound=np.sqrt(out[:3])+fee
    return dict(label=label,source=original['sha256'],small=digest(small),cuts=cut.tolist(),stats=stats.tolist(),
                signed=np.sqrt(out[:3]).tolist(),cost=money.tolist(),tail=tail.tolist(),fee=fee.tolist(),upper=bound.tolist())
if __name__=='__main__':
    for s in sys.argv[3]:
        z=run(s,Path(sys.argv[1]),Path(sys.argv[2]))
        print(z,flush=True)
        name=loc/('emit_'+s+'.json')
        if '--write'in sys.argv:
            with name.open('x',encoding='ascii')as g:json.dump(z,g,indent=1);g.write('\n')
        else:assert z==json.loads(name.read_bytes())
