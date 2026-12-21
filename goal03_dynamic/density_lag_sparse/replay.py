"""Quick/complete verification of both sparse lifts. All temporary data outside the tree."""
from pathlib import Path
import sys,json,subprocess,gzip,shutil,os
here=Path(__file__).resolve().parent
def cmd(tag,*args):
    return [sys.executable,'-B','-X','utf8',here/(tag+'.py'),*args]
def replay(work,lag,space,first):
    work.mkdir(exist_ok=False)
    pre='first_'if first else ''
    (work/'trial.json').write_bytes(gzip.decompress((here/(pre+'trial.json.gz')).read_bytes()))
    shutil.copyfile(here/(pre+'overlap.json.gz'),work/'overlap.json.gz')
    def step(tag,*args):
        subprocess.run(cmd(tag,work,*args),check=True)
    step('lagaction','--test','--all')
    step('collect',lag,space)
    if not first:
        shutil.copyfile(here/'coherent.json',work/'coherent.json')
        step('coherent')
        step('check_action')
    stored=here/('first.json'if first else'checked.json')
    shutil.copyfile(stored,work/'checked.json')
    step('price_sparse')
def quick():
    from price_sparse import evaluate,read
    for pre,f in [('first_','first'),('','checked')]:
        u=read('density_lag_sparse/'+pre+'overlap')
        out=read('density_lag_sparse/'+f)
        trial=read('density_lag_sparse/'+pre+'trial')
        assert len(trial)==(2600 if pre else 15000)
        assert all(len(bytes.fromhex(h))in (7,8) and type(v)is int and abs(v)<2**54 for h,v in trial.items())
        assert json.loads(json.dumps(evaluate(u,out['params'])))==out
        print(len(trial),out['static'],out['H'])
if __name__=='__main__':
    assert __debug__
    if '--full'in sys.argv:
        i=sys.argv.index('--full')
        w,lag,space=map(Path,sys.argv[i+1:i+4])
        replay(w,lag,space,'--first'in sys.argv)
    quick()
