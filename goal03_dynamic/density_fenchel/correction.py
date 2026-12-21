"""Every bilinear correction and the norms of the joint equation residuals."""
import sys,json,os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_union'))
from form import s,F,root,read,P,Q,fmt
def run(space):
    src=read('density_extra_freq/forms')
    x=read('density_extra_freq/vectors')['inverse']+[read('density_union/answer')]+read('density_spectrum/answer')
    z=[[v*10**10 for v in row]for row in src['rhs']]+[read('density_union/join')['dot']]+read('density_spectrum/columns')['vectors']
    width=[[v*10**10 for v in row]for row in src['width']]+[[0]*s.ncol]*3
    assert len(x)==len(z)==len(width)==8 and Q==1<<40 and P==10**22
    assert all(len(row)==s.ncol and all(type(v)==int for v in row) for row in x+z+width)
    X=s.X
    assert X==10**18 and max(abs(v)for row in x for v in row)<9*X
    y=s.exact_mv(space,x)
    result=[]
    for b,c,u in zip(z,y,width,strict=True):
        assert min(u)>=0
        E=F(sum((abs(i*X-j*P)+t*X)**2 for i,j,t in zip(b,c,u)),(P*Q*X)**2)
        result.append(fmt(root(E)))
    patch=[[sum(i*j for i,j in zip(a,b))for a in x]for b in y]
    assert patch==list(map(list,zip(*patch)))
    old=read('density_union/inverse')
    assert Q*X**2==old['scale']
    for i,u in enumerate(('A','9','10')):
        for j,v in enumerate(('A','9','10')):
            assert patch[i+5][j+5]==old['patch'].get(u+v,old['patch'].get(v+u))
    return dict(residuals=result,matrix=patch,grid=Q*X**2)
if __name__=='__main__':
    result=run(Path(sys.argv[1]))
    print(result['residuals'])
    path=here/'correction.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:assert json.loads(path.read_bytes())==result
