"""Independently replay each stage in a clean interpreter. All inputs are frozen."""
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
import sys,os,json,subprocess
from fractions import Fraction as F
here=Path(__file__).resolve().parent
d=here.parent
assert __debug__
def execute(code,*args):
    return subprocess.check_output([sys.executable,'-B','-X','utf8',str(d/(code+'.py')),*args],
        cwd=d.parent,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
def data(name):return json.loads((d/(name+'.json')).read_bytes())
def check(code,name=None,*args):
    actual=json.loads(execute(code,*args))
    assert actual==data(name or code),code
    print('Verified',name or code,flush=True)
def audit(code,*args):
    output=execute(code,*args)
    print(code,output.decode().strip()[:130],flush=True)
def task(row):
    if row[0] is None:audit(*row[1:])
    else:check(*row)
def parallel(rows):
    with ThreadPoolExecutor(max_workers=3) as workers:list(workers.map(task,rows))
def manifest(folder):
    for row in (folder/'SHA256SUMS').read_text('utf8').splitlines():
        h,p=row.split('  ',1)
        assert sha256((d.parent/p).read_bytes()).hexdigest()==h,p
def replay(full):
    rows=[('static_tail/check','static_tail/checked'),('power_tail/cert','power_tail/checked'),
          (None,'power_tail/audit'),(None,'free_mean/audit'),(None,'linked_lag/audit'),
          (None,'free_mean/transfer_audit',*(['--full'] if full else [])),('free_mean/account',)]
    if full:
        rows.extend([('free_mean/sweep','free_mean/checked'),('free_mean/mix','free_mean/mixed'),
                     (None,'common_mass/verify'),('linked_lag/check','linked_lag/prices','--prices'),
                     ('linked_lag/check','linked_lag/combined')])
        for flag,name in [(['--plain'],'plain'),([],'weighted')]:
            for code,pre in [('weight',''),('subcell','subcell_')]:
                rows.append(('linked_lag/'+code,'linked_lag/'+pre+name,*flag))
        rows.extend([('free_mean/inputs','free_mean/'+k,k) for k in
            ('jac','source','direct','prepared','single','terminal','force','mark','gauss',
             'early','score','pairs','dual','prices')])
        rows.append(('free_mean/combine','free_mean/combined'))
    rows.extend([('face_lag/audit',),('face_lag/bound','face_lag/checked'),('face_lag/local',)])
    parallel(rows)
    a=data('free_mean/account')
    assert F(a['partial_lower'])>0 and a['full_sign'] is None and not a['reopen'] and not a['gate_D']
    print('One dynamic component covered. The full observable remains unsigned.')
if __name__=='__main__':
    manifest(here)
    replay('--full' in sys.argv)
