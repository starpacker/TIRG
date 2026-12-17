"""Read-only endpoint replay. --checks adds independent tests, --rebuild N uses a clean scratch tree."""
from pathlib import Path
import argparse, hashlib, json, os, re, subprocess, sys, tempfile, shutil
from decimal import Decimal as D, getcontext
getcontext().prec=50
base=Path(__file__).resolve().parent
root=base.parent
env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
def invoke(script,*args,cwd=root):
    print('checking',script,*args,flush=True)
    return subprocess.check_output([sys.executable,'-X','utf8','-B',str(cwd/'goal03r3'/(script+'.py')),*args],cwd=cwd,env=env).decode().replace('\r','')
def arrays(path,cold):
    import numpy as np
    with np.load(base/path) as a,np.load(cold/'goal03r3'/path) as b:
        assert set(a.files)==set(b.files)
        for key in a.files:
            assert np.array_equal(a[key],b[key]),(path,key)
def scratch(cpu):
    # Never use a previous outcome as input to a new test.
    out=Path(tempfile.mkdtemp(prefix='tirg_cold_mh_'))
    print('cold scratch',out,flush=True)
    for fold in ('goal03r3/bridge','goal03r3/bridge_tail','goal03r3/vector','goal03r3/visible','goal03r3/orbit','goal03r18','goal03r15'):
        (out/fold).mkdir(exist_ok=True,parents=True)
        for path in (root/fold).iterdir():
            if path.suffix in ('.py','.c','.sha256','.md','.txt'):
                shutil.copy2(path,out/fold/path.name)
    def run(*cmd):
        print(invoke(*cmd,cwd=out)[-350:])
    run('bridge/series','run',str(cpu))
    for i in range(128):arrays(f'bridge/parts/block{i:03}.npz',out)
    run('bridge/nearest','--rebuild')
    arrays('bridge/nearest.npz',out)
    run('bridge_tail/run','formal',str(cpu))
    run('bridge_tail/price','--merge')
    arrays('bridge_tail/upper.npz',out)
    run('bridge/leg_run',str(cpu))
    run('bridge/leg_run','merge')
    arrays('bridge/leg.npz',out)
    run('vector/center',str(cpu))
    for i in range(256):arrays(f'vector/parts/v{i:03}.npz',out)
    run('vector/inverse')
    assert (base/'vector/inverse.csv').read_bytes()==(out/'goal03r3/vector/inverse.csv').read_bytes()
    run('visible/integrate',str(cpu))
    arrays('visible/pairs.npz',out)
    print('identical static summaries; archive kept separate')
def digest():
    h=hashlib.sha256()
    for folder,pat in [('bridge/parts','block*.npz'),('vector/parts','v*.npz'),('bridge','leg.npz'),
                       ('bridge_tail','upper.npz'),('bridge','nearest.npz'),('vector','inverse.csv'),
                       ('visible','pairs.npz'),('clock','prefix.csv'),('oscillate','planes.txt'),('bridge','vector_price.json'),
                       ('weighted','mean.npz'),('pupil','main.npz'),('pupil','tails_*.npz'),('pupil','extra_*.npz'),
                       ('adjoint','beta.npz'),('weakdual/spectrum','candidate3.npz'),
                       ('weakdual','upper.npz'),('weakdual','main.npz'),('weakdual','supplement.npz'),
                       ('weakdual','selection.npz'),('weakdual','m_counts.npz'),
                       ('weakdual/orbit_flow','joint.npz'),('weakdual/orbit_flow','second.npz'),
                       ('visible/ashen','prior.npz'),('visible/common','opposite.npz'),
                       ('visible/profile','joint_*.npz'),('relief','law.npz'),('label','report.json'),
                       ('clock','counts.csv')]:
        files=sorted((base/folder).glob(pat))
        assert files
        for f in files:
            h.update(f.relative_to(base).as_posix().encode()+b'\0')
            h.update(hashlib.sha256(f.read_bytes()).digest())
    return h.hexdigest()
def audit():
    import numpy as np
    # Use Python integers to rule out modular wrap in the fixed-point accumulation.
    sums=np.zeros((8,29),object)
    for i in range(128):
        with np.load(base/'bridge/parts'/f'block{i:03}.npz') as z:
            assert int(z['part'])==i and len(str(z['sha']))==64
            assert z['min_abs_ell']>1.e-10
            sums+=z['logs'].astype(object)
            assert max(abs(sums.ravel()))<2**63
    for file,shape in [('bridge/leg.npz',(5,2,3,49)),('bridge_tail/upper.npz',(7,2,65))]:
        with np.load(base/file) as z:
            assert z['top'].shape==shape and len(set(z['sha']))==64
            assert (np.diff(z['top'],axis=0)<=0).all() and np.isfinite(z['top']).all()
    for folder in ('bridge','bridge_tail'):
        for sha,name in re.findall(r'([0-9A-Fa-f]{64})  ([\w.]+)',(base/folder/'freeze.md').read_text('utf-8-sig')):
            path=base/folder/name
            if not path.exists():path=base/'bridge'/name
            assert hashlib.sha256(path.read_bytes()).hexdigest()==sha.lower(),name
def report(checks=False):
    audit()
    for key in ('oscillate/barrier','oscillate/proof','bilinear/audit_oscillate','bridge/nearest'):
        invoke(key)
    if checks:
        for key in ('fold/exact','fold/collision','sectors/check','curvature/tests','curvature/lost',
                    'bridge_tail/check','bridge_review/audit','bridge_review/outer','increment/holomorphic','vector/audit','visible/verify'):
            out=invoke(key)
            print(out[-125:].strip())
        invoke('vector/terminal','--even')
    joint=invoke('bridge/reduce','--both').strip().splitlines()
    row=joint[-1]
    print(row)
    fee,second,normalized,lower=map(D,row.split()[-4:])
    assert normalized>D('.0004379405') and second<D('.000133602575') and fee<D('.000002681')
    assert lower>D('4.593e-8')
    assert joint[-3].startswith('reverse deterministic mean, centered, m, martingale, stop lower ')
    assert D(joint[-3].split()[-1])>D('.0004406207')
    for n,ceilings in [(9,('.474314','.455066','.435090')),(21,('.549428','.549526','.550011'))]:
        [values]=[s.split()[2:] for s in joint if s.startswith(f'norms {n} ')]
        assert len(values)==3 and all(0<D(v)<D(c) for v,c in zip(values,ceilings))
    line=invoke('increment/flow').strip().splitlines()[-1]
    assert line.startswith('normalized lower, second upper, KL lower ')
    (mu,_),(_,mm),(kl,_)=re.findall(r'\[([.0-9e+-]+), ([.0-9e+-]+)\]',line)
    print('clipped B',mu,mm,kl)
    assert D(mu)>D('.0004321686') and D(mm)<D('.000033235317') and D(kl)>D('1.7982e-7')
    assert 2*(D('.0004321686')/250)**2/D('.000033235317')>D('1.7982e-7')
    line=invoke('increment/observer_charge').strip().splitlines()[-1]
    assert line.startswith('normalized lower, second upper, KL lower ')
    (mu,_),(_,mm),(kl,_)=re.findall(r'\[([.0-9e+-]+), ([.0-9e+-]+)\]',line)
    print('charge B',mu,mm,kl)
    assert D(mu)>D('.0004360247') and D(mm)<D('.000025992059') and D(kl)>D('2.3406e-7')
    assert 2*(D('.0004360247')/250)**2/D('.000025992059')>D('2.3406e-7')
    line=invoke('increment/low/price').strip().splitlines()[-1]
    assert line.startswith('normalized lower, second upper, KL lower ')
    (mu,_),(_,mm),(kl,_)=re.findall(r'\[([.0-9e+-]+), ([.0-9e+-]+)\]',line)
    print('joint camera B',mu,mm,kl)
    assert D(mu)>D('.000439545164') and D(mm)<D('.000015054574') and D(kl)>D('4.10665e-7')
    assert 2*(D('.000439545164')/250)**2/D('.000015054574')>D('4.10665e-7')
    assert D('.48')*D('.000439545164')/250/D('.000015054574')<D('.057')
    line=invoke('increment/low/refined').strip().splitlines()[-1]
    assert line.startswith('normalized lower, second upper, KL lower ')
    (mu,_),(_,mm),(kl,_)=re.findall(r'\[([.0-9e+-]+), ([.0-9e+-]+)\]',line)
    print('polarized B',mu,mm,kl)
    assert D(mu)>D('.000439545164') and D(mm)<D('.000011743434') and D(kl)>D('5.26455e-7')
    assert 2*(D('.000439545164')/250)**2/D('.000011743434')>D('5.26455e-7')
    assert D('.48')*D('.000439545164')/250/D('.000011743434')<D('.072')
    price=json.loads((base/'bridge/vector_price.json').read_text())
    if checks:
        current=json.loads(invoke('label/pay','.008955417'))
        assert current['quartet']['.008955417']==price['quartet']['.008955417']
    assert price['quartet']['.008955417']['upper']<.078104
    for script,who,x in [('visible/certificate','B','.059106480'),('visible/occupancy','A','.008033338')]:
        line=invoke(script).strip().splitlines()[-1]
        print(line)
        assert line.startswith('direction '+who+' [') and D(line.split(',')[-1].replace(']',''))<D(x)
    post=invoke('visible/posterior').strip().splitlines()
    for line,prefix,cap in zip(post[-3:-1],('direction KL A','direction KL B'),('.007767248','.058685469')):
        assert line.startswith(prefix) and D(line.rsplit(',',1)[-1].replace(']',''))<D(cap)
        print(line)
    cost=D('.04103')+D(-8).exp()+3*D(-9).exp()+393217*D(-21).exp()+D('.000618')
    cost+=17*D(-11).exp()+D(-10).exp()+208*D(-14).exp()+2380*D(-16).exp()
    cost+=D('-8.25').exp()
    assert cost<D('.043684')
    A,U,L,V=map(D,('-239000000','.007767248','5.26455e-7','.058685469'))
    lo=A-2*V.ln()
    hi=U.ln()-2*L.ln()
    W=hi-lo
    print('event union',cost,'R',lo,hi,'width',W,'B span',(V/L).ln())
    assert (D('.0155512')/2+D('.0155512')**2/12+D('.0155512')**3/30>D('.006004238')+D('.966')*D('.001854586'))
    archive=json.loads((base/'CERTIFICATE.a260a2e.json').read_text())
    record=dict(goal='03R.3 discrete reversal defect',baseline='a260a2e4e4c2ee398c1d2bcb80914a3c4ab1bff0',
        status='INCONCLUSIVE',reopen=False,gate_D_passed=False,units=archive['units'],target=archive['target'],
        conditional_population_intervals={'A':{'lower_log':int(A),'upper':float(U)},'B':{'lower':float(L),'upper':float(V)}},
        contrast={'definition':'ln I_A - 2 ln I_B','lower':float(lo-D('.000001')),'upper':float(hi+D('.000001')),
            'width_upper':float(W+D('.000002')),'B_log_width_upper':float((V/L).ln()+D('.000001'))},
        B_projection={'clip':.48,'normalized_mean_lower':.000439545164,'raw_period':.004,'observable_second_upper':.000011743434,
            'Q_upper':.0155512,'q':1,'residual_upper':.015550937,'path_comparison_only':False},
        held_out_access=False,physical_trajectories_added=0,
        separate_results={'continuous_startup':{'A':[2.99e-11,.002528934],'B':[4.74e-8,.08668]},
            'continuous_stationary':{'A':[0,.021881],'B':[3.865e-12,.021798],'cold_B_lower':3.75156e-12}},
        numerical_conditions='bridge/proof.md, bridge_tail/theory.md, increment/MATCHED.md, increment/CHARGE.md, increment/BRANCH.md, increment/low/SECANT.md, increment/low/REFINED.md, vector/proof.md, vector/even.md, visible/proof.md, visible/posterior.md and their cited predecessor conditions',
        discrete_failure_union_upper=.043684,ideal_static_inputs_required=True,all_operations_interval_certified=False,
        independent_final_prices_only=False,critical_exponents_identified=False,
        drive54_directional_L1_only={'A':2.8e-18,'B':3.9e-18,'used_for_main_endpoints':False},
        statistic_digest=digest(),previous_file='CERTIFICATE.a260a2e.json')
    assert D('.0155512')-L/2<D(str(record['B_projection']['residual_upper']))
    if checks:
        for key,args in [('weakdual/receipt',[]),('weakdual/selection',[]),
                         ('weakdual/orbit_flow/checks',[]),('weakdual/spectrum/examples',[]),
                         ('pupil/audit/matching',[]),('pupil/audit/replay',[]),
                         ('visible/ashen/floor',['prefix']),('adjoint/power_test',[]),
                         ('relief/test',[]),('relief/fiber',[]),('weighted/terminal',['--checks'])]:
            out=invoke(key,*args)
            print(out[-110:].strip())
    result=json.loads(invoke('marginal').splitlines()[-1])
    from quote_population import price as population
    return population(record,result)
if __name__=='__main__':
    if '--historical' not in sys.argv:raise SystemExit('WITHDRAWN: see gibbs_fix/ISSUE.md. Reproduction only with --historical.')
    p=argparse.ArgumentParser()
    p.add_argument('--historical',action='store_true')
    p.add_argument('--rebuild',type=int,default=0,metavar='WORKERS')
    p.add_argument('--checks',action='store_true')
    p.add_argument('--emit',action='store_true',help='print JSON to stdout instead of comparing it')
    a=p.parse_args()
    if a.rebuild:
        assert a.rebuild>0
        scratch(a.rebuild)
    cert=report(a.checks)
    cert.update(status='WITHDRAWN: wrong Gibbs proposal correction in ancestor research053',valid_population_endpoints=False)
    if a.emit:print(json.dumps(cert,indent=2))
    else:
        assert json.loads((base/'DIAGNOSTIC_053.json').read_text('utf-8'))==cert
        print('historical arithmetic matched; invalidated population inputs')
