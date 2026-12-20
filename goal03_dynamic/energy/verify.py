"""Verify the new dynamical bounds without drawing a sample or writing a table."""
from pathlib import Path
from hashlib import sha256
import json, sys, os, subprocess
root=Path(__file__).resolve().parents[2]
d=root/'goal03_dynamic'
def run(name,*args):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/name),*args],cwd=root,env=env)
if __name__=='__main__':
    assert __debug__
    for line in (d/'energy/SHA256SUMS').read_text('utf8').splitlines():
        digest,filename=line.split('  ',1)
        assert sha256((root/filename).read_bytes()).hexdigest()==digest,filename
    print(run('verify.py',*sys.argv[1:]).decode('utf8'),flush=True)
    for a,b in [('t228/check','t228/checked'),('local/local','local/local'),
                ('energy/coercive','energy/bound'),('energy/trial','energy/trial'),
                ('energy/sector','energy/sector'),('edge2/check','edge2/checked'),
                ('energy/account','energy/account')]:
        result=json.loads(run(a+'.py'))
        assert result==json.loads((d/(b+'.json')).read_bytes()),a
        print('Reproduced',b,flush=True)
    print('New endpoint',result['physical_laws']['B']['I_0_ss'])
    assert not result['gate_D'] and not result['reopen']
    print('A sign open. Gate D not passed.')
