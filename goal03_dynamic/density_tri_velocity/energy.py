"""A direct energy test using the later density-radius certificate."""
from pathlib import Path
from fractions import Fraction as F
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_compensate_check'))
import score as s
def read(x):return json.loads((here.parent/(x+'.json')).read_bytes())
def run():
    x=read('density_mark_center/mass_checked')
    sig=F(x['sigma']);sig2=F(x['sigma2']);assert sig**2<=sig2
    j=read('density_compensate/energy')
    b=F(j['b']);eta=F(j['eta'])
    R,C=s.cut()
    assert 0<eta<1 and eta==F(s.fetch('candidate')['lam'])/2
    assert b>=(1-eta)*F(s.fetch('field')['I_upper'])
    tab=read('density_small_k/checked')
    tests=read('density_small_k/tests')
    result={}
    for key,v in tab.items():
        k=F(int(key),100)
        B=F(v['budget'])
        w=list(map(F,tests[key]))
        a,d,p2=s.trial(w,b,eta)
        p=s.root(p2)
        assert d>0 and p>=0 and p*p>=p2 and a>sig*p
        t=(1+k)/(1-eta)
        u=R-t*b
        assert u>0 and B>=t*(b-a*a/(d+t*p2/u))+R*(C-1)
        joint=(B+R*sig2-R*(C-1))/(1+k)
        direct=(b*(1+sig2)-(a-p*sig)**2/d)/(1-eta)
        assert 0<direct<joint
        result[key]=dict(a=str(a),d=str(d),p=s.ceiling(p),direct=s.ceiling(direct),joint=s.ceiling(joint))
    value,key=min((F(v['direct']),k)for k,v in result.items())
    return dict(energy=s.ceiling(value),key=key,cases={k:{t:v[t]for t in ('direct','joint')}for k,v in result.items()},
         sigma=x['sigma'],sigma2=x['sigma2'],test={k:result[key][k]for k in ['a','d','p']})
if __name__=='__main__':
    out=run()
    print({k:v for k,v in out.items()if k!='test'})
    if '--store'in sys.argv:
        with (here/'energy.json').open('x')as f:json.dump(out,f,indent=1);f.write('\n')
    else:assert out==read('density_tri_velocity/energy')
