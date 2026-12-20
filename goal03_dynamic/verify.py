"""Read-only replay. --full also checks all upper ranks on 163840 archived rows."""
from hashlib import sha256
from pathlib import Path
import json, os, subprocess, sys

here=Path(__file__).resolve().parent
repo=here.parent
def main():
    assert __debug__ and sys.version_info>=(3,10)
    env=os.environ.copy()
    env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    files=(here/'SHA256SUMS').read_text('utf8').splitlines()
    for line in files:
        digest,key=line.split('  ',1)
        assert sha256((repo/key).read_bytes()).hexdigest()==digest,key
    print('Input and certificate hashes:',len(files),flush=True)
    def run(p):
        return subprocess.check_output([sys.executable,'-B','-X','utf8',str(p)],env=env,cwd=repo)
    def replay(p,q):
        assert json.loads(run(here/p))==json.loads((here/q).read_bytes()),p
        print('Reproduced',q,flush=True)
    replay('coupling/receipt.py','coupling/receipt.json')
    if '--full' in sys.argv:
        replay('review/audit.py','review/audit.json')
        for old in ['goal03r14/physics.py','goal03r4/steady.py']:
            run(repo/old)
            print('Rechecked',old,flush=True)
    else:
        print('Use --full for directed rank, shell and camera checks.',flush=True)
    replay('coupling/products.py','coupling/products.json')
    replay('midpoint_check.py','midpoint_check.json')
    replay('current/price.py','current/price.json')
    replay('velocity.py','velocity.json')
    replay('edge_review/check.py','edge_review/checked.json')
    replay('budget.py','budget.json')
    result=json.loads((here/'budget.json').read_bytes())
    print('Continuous stationary A, B KL intervals (nats):',
          [v['I_0_ss'] for v in result['physical_laws'].values()])
    assert not result['gate_D'] and not result['reopen']
    print('Finite-lag A OPEN. Gate D NOT PASSED.')
if __name__=='__main__':
    main()
