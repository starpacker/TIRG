"""Check the restored joint angular premises and all historical angular prices.
Run this module in a fresh interpreter with assertions enabled.
No legacy output file is written. The second column of 273/306 and all
published integers are checked, including the 340 last-price extension.
"""
from pathlib import Path
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
import sys,csv,runpy
here=Path(__file__).resolve().parent
repo=here.parents[1]
def rows(path):
    with (repo/path).open() as f:return [tuple(map(int,row)) for row in csv.reader(f)]
def moments():
    for part in ('research136/cert.py','research042/check.py'):
        sys.path.insert(0,str((repo/part).parent))
        runpy.run_path(str(repo/part))
    src=repo/'research030/independent.py'
    ctx={'__file__':str(src)}
    code=src.read_text().split('iv.dps=100')[0]
    assert code.endswith(" assert mu<F('.000466') and var<F('3.8e-8')\n")
    exec(code+" if r==4:assert mu<F('.000399') and var<F('2.683e-8')\n",ctx)
def angular():
    sys.path.insert(0,str(here.parent/'gibbs_fix'))
    import honest
    assert honest.angular()
    sys.path.insert(0,str(repo/'research214'))
    from new import radial,R,iv
    from cone import upper,low
    data=list(csv.reader((repo/'research132/counts.csv').open()))
    for index,(i,k,v) in enumerate(data):
        p=honest.bound(int(honest.raw(128)['T'][index*10]),128*16384)
        q=upper(int(k),v)
        assert q.a>=honest.rr(p).b
        if int(i)==138:assert q<low(R('4.06'))
    assert iv.dps==32
    print('132 thresholds verified from 128 new blocks')
    E=rows('research338/excess.csv')
    grid=list(range(400,801,2))+list(range(805,1201,5))+list(range(1210,2001,10))+list(range(2025,4701,25))
    assert [i for i,m in E]==grid
    for i,m in E:
        u=64*radial.excess(i)
        assert 0<u<R(m)/10**36,i
    print('338 excess inequalities',len(E))
    sys.path.insert(0,str(repo/'goal03r18'))
    from clock import stops,rr
    assert [int(10*t) for t,p in stops]==list(range(8,31,2))+list(range(31,141))
    iv.dps=32
    extremes={30:'1.82e-18',40:'2e-21',60:'9.36e-29',140:'4.259e-51'}
    for t,p in stops:
        j=int(t*10)
        ks=[int(j*156.25*a/100) for a in [80,85,90,92,94,96,98]] if j<=30 else [146*j]
        r=min(radial.excess(k)/(R(j)/640-R(k)/100000) for k in ks)
        assert 0<r<rr(p), (j,r,rr(p))
        if j in extremes:
            assert rr(p)<R(extremes[j])
            print('passive stop',j,r.b)
    print('273 + 306 stop prices with goal03r18 display allowance',len(stops))
def active():
    # 054: only the new W probability and its geometric continuation,
    # never the original binomial p-value.
    ctx={}
    code=(repo/'research054/interval.py').read_text()
    exec(code.split("a=1-p")[0]+code[code.index("assert low(R('3.99'))"):code.index('def H(lo,hi):')]+
         code[code.index("r=R('3.99')"):code.index("z=R('3.4')")],ctx)
    spec=spec_from_file_location('active340',repo/'research340/call.py')
    active340=module_from_spec(spec)
    spec.loader.exec_module(active340)
    assert max(active340.E)==4700
    f,g=active340.build(1),active340.build(2)
    actual=rows('research340/cost.csv')
    assert sorted(f)==sorted(g)==[i for i,a,b in actual]
    assert all(a>=f[i] and b>=g[i] for i,a,b in actual)
    print('340 forward and max inequalities',len(actual),sum(a==f[i] and b==g[i] for i,a,b in actual))
if __name__=='__main__':
    assert __debug__
    if len(sys.argv)==1:moments()
    angular()
    active()
