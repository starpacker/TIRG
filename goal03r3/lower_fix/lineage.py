"""Recheck dependency boundaries of research022 and the continuous 03R.22 sign."""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
from fractions import Fraction as F
import sys,subprocess,os
here=Path(__file__).resolve().parents[2]
env=dict(os.environ,PYTHONUTF8='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
def launch(name):
    text=subprocess.check_output([sys.executable,'-X','utf8','-B',str(here/name)],cwd=here,env=env)
    lines=text.decode().splitlines()
    print(name,len(lines),'lines')
    print(*lines[-3:],sep='\n',flush=True)
    return lines
def run():
    z=here/'archive/TIRG_D_ITER_013.zip'
    print('013 ZIP digest',sha256(z.read_bytes()).hexdigest())
    with ZipFile(z) as a:
        for x in ('tensor_bound','stop','population','hazard','finite10','alternate10','chain_check','wing','chain'):
            data=a.read('iter013/'+x+'.py')
            assert not any(k in data for k in (b'research053',b'research132',b'research214',b'research338'))
            print(x,sha256(data).hexdigest())
    launch('research022/check.py')
    # Only the deterministic current-speed channel from 156/157/159.
    assert F('.026087')/F('.016')<F('1.631')
    launch('research159/cert.py')
    launch('goal03r21/edge.py')
    lines=launch('goal03r22/replay.py')
    upper=next(k for k in reversed(lines) if k.startswith('normalized, mean, second moment, KL floor '))
    mu,mean,m,kl=map(F,upper.split()[-4:])
    assert mu>F('.00033737') and mean>F('1.3495e-6')
    assert m<F('.94223') and kl>F('3.865e-12')
    print('stationary B display check',*map(float,(mu,mean,m,kl)))
if __name__=='__main__':run()
