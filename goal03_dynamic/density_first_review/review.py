"""Reproduce the independent schedule and numerical accounting diagnostics."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import frames,account_check as verify,json,sys
from decimal import Decimal as D
from pathlib import Path
def build():
    shape=frames.check()
    numbers=verify.calc()
    pilot=verify.read('density_first_total/pilot')
    for a,b in (('q','q'),('shared','projected'),('velocity','T_radius'),('explicit','T_center'),('radius','total_charges')):
        verify.near(pilot[a],numbers[b],'1e-13')
    verify.near(pilot['diagnostic'][0],numbers['diagnostic_lower'],'1e-13')
    return dict(schedule=shape,account=numbers,status="diagnostic only")
if __name__=='__main__':
    outfile=Path(__file__).with_name('audit.json')
    result=json.loads(json.dumps(build(),default=str))
    if '--write'in sys.argv:
        with outfile.open('x')as f:json.dump(result,f,indent=1);f.write('\n')
    old=json.loads(outfile.read_bytes())
    for k in ('relative','absolute'):
        assert old['schedule'].pop(k)<1e-10 and result['schedule'].pop(k)<1e-10
    assert old==result
    print('tags',result['schedule']['distinct_tags'],'scalar tests',result['schedule']['tests'])
    for k in ('diagnostic_lower','guarded_comparison'):print(k,result['account'][k])
