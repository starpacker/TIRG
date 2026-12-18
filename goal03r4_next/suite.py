"""Verification entry for the first set of retained-movie constructions. No simulations."""
from pathlib import Path
import os,sys,json,subprocess
base=Path(__file__).resolve().parent
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
assert __debug__ and not env.get('PYTHONOPTIMIZE')
def run(fn,ref=None,args=()):
    task=base/fn
    raw=subprocess.check_output([sys.executable,'-B','-X','utf8',task.name,*args],cwd=task.parent,env=env)
    s=raw.decode('utf8').replace('\r','').rstrip()
    label='passed'
    if ref:
        t=(base/ref).read_text('utf8').strip()
        if ref.endswith('.json'):assert json.loads(s)==json.loads(t)
        if s==t:label+=' and matched text'
        else:label+=' with text difference'
    print(fn,*args,label,s.splitlines()[-1][:85],flush=True)
    if '--show' in sys.argv:print(s)
if __name__=='__main__':
    run('audit.py',args=['--verify','--hashes'])
    for i in ('duplex','duplex_checks'):run(i+'.py','logs/'+i+'.txt')
    for i in ('rank','check_counts','mesh','finite','gate','stress','outer','outer_checks'):
        run('sectors/'+i+'.py','sectors/'+i+'.txt')
    run('characteristic/replay.py')
    for i in ('skeleton','curl_pair','floor'):
        run('skeleton/'+i+'.py',None if i=='floor' else 'skeleton/'+i+'.txt')
    run('upper_a/price.py','upper_a/price.json')
    run('upper_a/independent.py','upper_a/independent.txt')
    if '--blocks' in sys.argv:run('upper_a/formal.py',args=['audit'])
    for name,receipt in [('checks','joint_checks'),('tail','conditional_tails'),('price','cube')]:
        run('joint_fiber/'+name+'.py','logs/'+receipt+'.txt')
