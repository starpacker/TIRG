"""Replay the common coupling, static insertion, cochain reduction and diagnostic."""
from hashlib import sha256
from pathlib import Path
import subprocess,json,sys,os
d=Path(__file__).resolve().parents[1]
root=d.parent
full='--full' in sys.argv
def call(name,*args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(name+'.py')),*args],cwd=root,
      env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1'))
def replay(s,t=None,*args):
    t=s if not t else t
    a=json.loads(call(s,*args))
    b=json.loads((d/(t+'.json')).read_bytes())
    assert a==b,t
    print('Reproduced',t,flush=True)
    return a
if __name__=='__main__':
    assert __debug__
    for line in (d/'gauge/SHA256SUMS').read_text('utf8').splitlines():
        h,key=line.split('  ',1)
        assert sha256((root/key).read_bytes()).hexdigest()==h,key
    if full:
        print(call('energy/verify','--full').decode('utf8'),flush=True)
        replay('weighted/moments')
    replay('zero_static/check','zero_static/checked')
    replay('weighted/history')
    replay('scalar/check','scalar/checked')
    replay('scalar/drift')
    replay('triangle2/finite')
    if full:
        for name in ['static_price','weighted','moments','cross','first_omitted']:
            replay('triangle2/'+name)
    replay('mixed/check','mixed/checked')
    replay('gauge/pivot')
    replay('gauge/two')
    if full:
        replay('gauge/pressure')
        replay('gauge/pressure','gauge/both','--both')
        replay('gauge/seven')
        replay('gauge/seven','gauge/low','--low')
    ans=replay('gauge/budget')
    assert not ans['phase03_reopen'] and not ans['gate_D']
    print('Static lower',ans['trial_after_new_gauge']['before_dynamic_lower'])
    print('Signed physical dynamics OPEN. Gate D NOT PASSED.')
