import sys,subprocess,concurrent.futures
from pathlib import Path
here=Path(__file__).parent
def job(i):
 with open(here/f'job{i}.txt','w') as f:
  return subprocess.call([sys.executable,'-B',str(here/'calc.py'),str(i)],stdout=f,stderr=f)
with concurrent.futures.ThreadPoolExecutor(4) as pool:print(list(pool.map(job,range(8))))
