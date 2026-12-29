"""Deterministic validation of the TIRG Agent3 supplement."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,sys,subprocess,os
if not __debug__:raise RuntimeError("Assertions are necessary. Omit -O")
root=Path(__file__).resolve().parent
hashes=root/'SHA256SUMS'
if hashes.exists():
    for line in hashes.read_text().splitlines():
        sha,name=line.split("  ",1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
    print("SHA256SUMS verified",flush=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
def run(name):
    path=root/name
    return subprocess.check_output([sys.executable,"-B",path.name],cwd=path.parent,env=env,text=True)
tasks=['bridge/physical_check.py','bridge/spatial_check.py','current/check.py','mass/check.py','kl/check.py','rays/two_rays.py','rays/graph.py','rays/b_fourth.py']
with ThreadPoolExecutor(max_workers=2) as pool:
    for name,data in zip(tasks,pool.map(run,tasks)):
        print('\n----',name,'----\n'+data.strip(),flush=True)
print('\n8 deterministic scripts passed. No physical trajectories or confirmation data. Gate D open.')
