"""Damped, fixed-grid trial with one full action for the final error."""
from hist import *
def export(w,n):
    api=library(w,'correct')
    api.combine.argtypes=[ct.c_char_p]*3
    name=f'candidate8_{n}'
    try:
        rc=api.combine(*paths(w,'b8',f'x8_{n}'),output(w,name))
        assert not rc,rc
    finally:close(api)
    return digest(w/name)
def iterate(w,first,steps):
    validate(w)
    assert digest(w/'rhs8')==json.loads((folder8/'force.json').read_bytes())['sha256']
    step=library(w,'correct')
    act=library(w,'force')
    step.advance.argtypes=[ct.c_char_p]*3+[ct.c_int]*2
    act.residual.argtypes=[ct.c_char_p]*5+[ct.c_int64]
    stats=[]
    if first>1:
        tail=json.loads((folder8/f'action{first-1}.json').read_bytes())['steps'][-1]
        assert digest(w/f'x8_{first-1}')==tail['trial']
        assert digest(w/f'r8_{first-1}')==tail['last']['sha256']
    try:
        for i in range(first,steps+1):
            print('iteration',i,file=sys.stderr,flush=True)
            num=1000 if i==1 else 766
            old=None if i==1 else os.fsencode(w/f'x8_{i-1}')
            src='rhs8' if i==1 else f'r8_{i-1}'
            dest=f'x8_{i}'
            rc=step.advance(old,os.fsencode(w/src),output(w,dest),num,1000)
            assert not rc,rc
            residual=f'r8_{i}'
            rc=act.residual(*paths(w,'b8','edges8','rhs8'),output(w,residual),os.fsencode(w/dest),c.S.lin*S//1)
            assert not rc,rc
            h0=histogram(w,residual)
            print(i,h0['negative'],flush=True,file=sys.stderr)
            stats.append(dict(i=i,trial=digest(w/dest),last=h0))
    finally:
        close(step)
        close(act)
    return dict(steps=stats,sha256=export(w,steps))
if __name__=='__main__':print(json.dumps(iterate(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])),indent=1))
