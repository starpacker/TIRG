"""Verify the inverse correction by integer matrix-vector products and a scalar remainder."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil, isqrt
import os,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1'
place=Path(__file__).resolve().parent
sys.path.insert(0,str(place.parent/'density_outer'))
import signed as s
from signed import np
assert __debug__
def root(v):
    assert v>=0
    return F(isqrt((10**44*v)//1)+1,10**22)
def up(v):
    n=ceil(v*10**16)
    return ('-' if n<0 else '')+str(abs(n)//10**16)+'.'+str(abs(n)%10**16).zfill(16)
def verify(space,write):
    data=json.loads((place/'forms.json').read_bytes())
    src=s.read('density_compensate/energy')
    k=F(src['b'])/144
    ell=1-F(src['eta'])-k
    assert k*144==F('43.27802432937124') and 1-ell-k==F('.632310375')
    X=10**18
    P=1<<40
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    path=place/'vectors.json'
    if write:
        rows=s.propose(space,[[v*10**10 for v in a]for a in data['rhs']])
    else:
        trial=json.loads(path.read_bytes())
        rows=trial['inverse']
    assert len(rows)==5 and all(len(x)==7959 and all(type(v)==int and abs(v)<9*X for v in x)for x in rows)
    z=s.exact_mv(space,rows)
    M=np.array([[F(sum(r*t for r,t in zip(a,y)),X*X*P)for a in rows]for y in z],dtype=object)
    A=np.array([[F(x) for x in row]for row in data['matrix']],dtype=object)
    assert np.array_equal(A,A.T) and np.array_equal(M,M.T)
    costs=[]
    for rhs,width,y in zip(data['rhs'],data['width'],z):
        assert len(rhs)==len(width)==len(y) and min(width)>=0
        costs.append(root(F(sum((abs(r*10**6-f)+e*10**6)**2 for r,e,f in zip(rhs,width,y)),(P*X)**2)))
    tests=('original','constant','constant_low','constant_low_Qg','constant_low_Qg_Q1')
    ret={};points={}
    for j,name in enumerate(tests):
        if write:
            H=np.asarray((A+M)[:1+j,:1+j],dtype='d')
            x=np.linalg.solve(H[1:,1:],-H[0,1:])
            pts=[round(float(t)*10**12)for t in x]+[0]*(4-j)
        else:pts=trial['coefficients'][name]
        assert len(pts)==4 and all(type(t)==int for t in pts)and not any(pts[j:])
        points[name]=pts
        v=np.array([F(1)]+[F(i,10**12)for i in pts],dtype=object)
        raw=v@A@v
        quad=v@M@v
        err=np.abs(v)@costs
        correction=(root(quad)+err*root(1/floor))**2
        a=(raw+correction)/(4*k*ell)
        assert a>0
        ret[name]=dict(raw=up(raw),quadratic=up(quad),residual=up(err),inverse=up(correction),tail_energy=up(a))
    if write:
        with path.open('x',encoding='ascii')as f:json.dump(dict(inverse=rows,coefficients=points),f,separators=(',',':'));f.write('\n')
    return ret
if __name__=='__main__':
    write='--write'in sys.argv
    data=verify(Path(sys.argv[1]),write)
    p=place/'checked.json'
    if write:
        with p.open('x',encoding='ascii')as f:json.dump(data,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==data
    print(json.dumps(data,indent=1))
