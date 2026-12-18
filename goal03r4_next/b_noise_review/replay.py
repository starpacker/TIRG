"""Read-only sequential replay of the current b_noise reports in separate interpreters."""
from pathlib import Path
from hashlib import sha256
import subprocess,sys,os
src=Path(__file__).resolve().parents[1]/'b_noise'
def main():
    assert __debug__
    for name in ('checks','projected','orbit','mixed','tails','edge'):
        p=src/(name+'.py')
        data=subprocess.check_output([sys.executable,'-B','-X','utf8',str(p)],
            env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'))
        def normalize(x):return x.decode('utf-8-sig').replace('\r\n','\n').strip()
        a=normalize(data);b=normalize(p.with_suffix('.txt').read_bytes())
        assert a==b,(name,a[:80],b[:80])
        print(name,len(a.splitlines()),sha256(a.encode('utf8')).hexdigest(),flush=True)
if __name__=='__main__':main()
