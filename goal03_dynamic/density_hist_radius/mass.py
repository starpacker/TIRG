"""Exact price for the distance to the fourth order signed density, not the distance to 1."""
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_extra_freq'))
before=set(sys.modules)
paths=sys.path.copy()
import project as a
from project import F, up, r, T, P, np
# Keep separate historical module namespaces as for stand-alone runs.
for name in set(sys.modules)-before:
    if str(here.parent) in str(getattr(sys.modules[name],"__file__","")):sys.modules.pop(name)
sys.path[:]=paths
import solve as sol
def config(k):
    ell=1-a.eta-k
    alpha=ell/k
    d=k*144-a.b
    assert 0<alpha<F(1,4) and d>0
    a.k=r.k=k
    a.alpha=r.alpha=alpha
    a.ell=r.ell=ell
    r.metric=lambda lam,x=alpha: F('2.88') if not lam else (1+x)*lam-144 if lam>144 else lam-144
    return d
def collect(space,k):
    d=config(k)
    h,g,l,b,w=r.low()
    one=list(a.raw1())
    fixed=r.read('density_adjoint4/fixed')
    mat=a.form(h,l,b,w,one,fixed['hist'])
    vals,row=r.small(h,l,b,w)
    with r.native('integer.c')as api:
        r.setup(api,h,g,vals)
        raw=r.cross(api,space)
    # compact columns plus the projection of the residual to negative rows
    v,e=a.cross(space,h,g,l,b,w,one)
    def rows(z,p):
        q1,q2,q3,q4=p
        return [z,q1,q2,[i+j for i,j in zip(z,q3)],q4]
    return dict(k=str(k),d=str(d),matrix=mat,rhs=rows(raw['rhs'],v),width=rows(raw['radii'],e))
def project(space,forms,trial=None):
    k=F(forms['k'])
    d=config(k)
    assert d==F(forms['d'])
    s=sol.s
    floor=F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])
    assert floor>F(1,8192)
    X=10**18
    rows=trial['inverse'] if trial else s.propose(space,[[v*10**10 for v in r]for r in forms['rhs']])
    assert len(rows)==5 and all(len(x)==7959 and all(type(v)==int and abs(v)<9*X for v in x)for x in rows)
    z=s.exact_mv(space,rows)
    M=np.array([[F(sum(r*t for r,t in zip(a,y)),X*X*P)for a in rows]for y in z],dtype=object)
    A=np.array([[F(x) for x in row]for row in forms['matrix']],dtype=object)
    assert np.array_equal(A,A.T) and np.array_equal(M,M.T)
    costs=[]
    for rhs,width,y in zip(forms['rhs'],forms['width'],z):
        assert len(rhs)==len(width)==len(y) and min(width)>=0
        costs.append(sol.root(F(sum((abs(r*10**6-f)+e*10**6)**2 for r,e,f in zip(rhs,width,y)),(P*X)**2)))
    if trial:pts=trial['point']
    else:
        H=np.asarray(A+M,dtype='d')
        pts=[round(float(t)*10**12)for t in np.linalg.solve(H[1:,1:],-H[0,1:])]
    v=np.array([F(1)]+[F(i,10**12)for i in pts],dtype=object)
    raw=v@A@v
    quad=v@M@v
    err=np.abs(v)@costs
    correction=(sol.root(quad)+err*sol.root(1/floor))**2
    price=(raw+correction)/(4*k*d)
    result=dict(k=str(k),d=str(d),point=pts,raw=up(raw),quadratic=up(quad),residual=up(err),
                inverse=up(correction),error2=up(price),error=up(sol.root(price)))
    return result,dict(point=pts,inverse=rows)
def check(space,tag):
    import gzip
    def load(name):
        p=here/(tag+'_'+name+'.json.gz')
        if p.is_file():return json.loads(gzip.decompress(p.read_bytes()))
    def save(name,o):
        p=here/(tag+'_'+name+'.json.gz')
        if '--save'in sys.argv and not p.exists():
            with p.open('xb')as f:f.write(gzip.compress(json.dumps(o,separators=(',',':')).encode(),mtime=0))
        elif p.exists():assert o==load(name)
    k=F(int(tag),1000)
    forms=load('forms')
    if forms is None or '--full'in sys.argv:
        forms=collect(space,k)
        save('forms',forms)
    assert F(forms['k'])==k
    print('Forms OK',tag,flush=True)
    result,solution=project(space,forms,load('trial'))
    print(result,flush=True)
    save('trial',solution)
    p=here/(tag+'.json')
    if '--save'in sys.argv and not p.exists():
        with p.open('x')as f:json.dump(result,f,indent=1);f.write('\n')
    elif p.exists():assert result==json.loads(p.read_bytes())
if __name__=='__main__':
    check(Path(sys.argv[1]),sys.argv[2])
