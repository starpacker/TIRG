"""Run without arguments for local checks; --raw regenerates 06–09, --confirmation regenerates 10."""
from pathlib import Path
import os,sys,re,math,hashlib,argparse,tempfile,subprocess,json,shutil

ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(name):return Path(name).read_text()
def load(name):return json.loads(read(name))
def check_files():
    lines=read('SHA256SUMS').splitlines()
    for line in lines:
        h,p=line.split('  ',1)
        assert sha(p)==h,p
    for path in ROOT.glob('*.md'):
        for link in re.findall(r'\]\(([^)\n]+)\)',path.read_text()):
            if '://' not in link and not link.startswith('#'):
                assert Path(link.split('#')[0]).exists(),link
    print('verified files',len(lines),flush=True)

def run(script,*args,base=ROOT):
    p=subprocess.run([sys.executable,'-B',script+'.py',*args],cwd=base,check=True,stdout=subprocess.PIPE)
    print('ran',script,*args,flush=True)
    return p.stdout

def checks():
    for f in ('pair_check','counterexample','compare_cost'):
        assert run(f)==Path(f+'.txt').read_bytes()
    for f in ('development','synthetic','cycle_gap','ordinal'):run(f)
    with tempfile.TemporaryDirectory() as tmp:
        r=Path(tmp)
        for f in ('overview.py','movie_audit.json','ring.json','first_outcome.json','repeat_outcome.json','repeat_ordinal.json'):
            shutil.copyfile(f,r/f)
        run('overview',base=r)
        assert sha(r/'overview.svg')==sha('overview.svg')
    ids=set()
    trials=['first','repeat']
    if Path('confirm_seal.json').exists():
        trials+=['zero','search']
    for s in trials:
        pred=load(s+'_pred.json')
        out=load(s+'_outcome.json')
        if s in ('zero','search'):
            seal=load('confirm_seal.json')[s]
            keysha,predsha=seal['key_sha'],seal['prediction_sha']
        else:keysha,predsha=[row.split()[-1] for row in read(s+'_seal.txt').splitlines()]
        assert predsha==sha(s+'_pred.json')==out['prediction_sha'] and keysha==out['key_sha']
        source=['name','amp','setting','version','offset','raw_sha','center','bit_sha']
        key=[{k:v[k] for k in source} for v in out['results']]
        order={p[0]:i for i,p in enumerate(__import__('pack_trap').specs(range(9)))}
        key.sort(key=lambda t:order[t['name']])
        assert hashlib.sha256((json.dumps(key,indent=2)+'\n').encode()).hexdigest()==keysha
        assert pred['tests']==63*5601*48*(1 if s=='zero' else 201)
        if s=='zero':assert all(t['center']==0 for t in key)
        if s=='search':
            assert {r['raw_sha'] for r in key}=={r['raw_sha'] for r in load('zero_outcome.json')['results']}
        assert len(pred['results'])==len(out['results'])==63
        for v,r in zip(pred['results'],out['results']):
            assert v['id']==r['bit_sha'] and (s=='search' or v['id'] not in ids)
            ids.add(v['id'])
            a,b=v['left'],v['right']
            assert v['on']==r['predicted']==(2**(a+b)>=100*pred['tests']*(a+b+1)*math.comb(a+b,a))
            assert r['hit']==bool(v['on'] and r['amp'] and abs(3000000/v['period']/r['ref_bin']-1)<=.01)
        for amp,z in out['summary'].items():
            u=[v for v in out['results'] if v['amp']==int(amp)]
            assert z['n']==len(u)
            for k in ('predicted','hit','fft_predicted','fft_hit'):assert sum(v[k] for v in u)==z[k]
        print('verified predictions and key commitment',s,flush=True)
def compare(x,y):
    if isinstance(x,float):assert math.isclose(x,y,abs_tol=1e-7,rel_tol=1e-10),(x,y)
    elif isinstance(x,list):
        assert len(x)==len(y)
        for u,v in zip(x,y):compare(u,v)
    elif isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:compare(x[k],y[k])
    else:assert x==y,(x,y)

def raw(cache,jobs,confirmation=False):
    with tempfile.TemporaryDirectory() as tmp:
        r=Path(tmp)
        for f in ROOT.glob('*.py'):shutil.copyfile(f,r/f.name)
        cache.mkdir(exist_ok=True,parents=True)
        (r/'data').mkdir()
        (r/'data'/'trap').mkdir()
        # Avoid writes to archived keys. Only downloaded source bytes are shared.
        for pat in ('*.deflate','central'):
            for p in (cache/'trap').glob(pat):
                (r/'data'/'trap'/p.name).symlink_to(p.resolve())
        for p in ('638_3-2.avi','ring.txt'):
            if (cache/p).is_file():(r/'data'/p).symlink_to((cache/p).resolve())
        fixed=['zero_pred.json','search_pred.json','confirm_seal.json','zero_outcome.json','search_outcome.json']
        if confirmation:
            run('confirm','prepare','--jobs',str(jobs),base=r)
            run('confirm','unblind',base=r)
            for f in fixed:
                compare(load(f),load(r/f))
            print('verified additional confirmation',len(fixed),flush=True)
            return
        for script in ['ring','ring_audit','ring_gap','movie','movie_audit']:
            run(script,base=r)
        for s in ['first','repeat']:
            run('pack_trap',s,'--jobs',str(jobs),base=r)
            run('blind','blind/'+s,s+'_pred.json','--jobs',str(jobs),base=r)
            run('unlock',s,base=r)
            run('cycle_gap',s,base=r)
            run('ordinal',s,base=r)
            assert sha(r/(s+'_pred.json'))==sha(s+'_pred.json')
        files=sorted(v.name for v in ROOT.glob('*.json') if v.name!='training.json' and v.name not in fixed)
        assert sorted(v.name for v in r.glob('*.json'))==files
        for f in files:compare(load(f),load(r/f))
        print('verified raw outputs',len(files),flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser()
    p.add_argument('--confirmation',action='store_true')
    p.add_argument('--raw',action='store_true')
    p.add_argument('--cache',type=Path,default=Path('data'))
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    check_files()
    checks()
    if a.raw:raw(a.cache.resolve(),a.jobs)
    if a.confirmation:raw(a.cache.resolve(),a.jobs,True)
