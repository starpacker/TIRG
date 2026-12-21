"""Recover the outward A1 table. Optional arguments rerun all deterministic envelope checks."""
import argparse,os,subprocess,sys,json
from pathlib import Path
import numpy as np
home=Path(__file__).resolve().parent
def run(name,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(home/(name+'.py')),*[str(x)for x in args]],check=True)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--work',type=Path,nargs=4,metavar=('one','five','ang','rh'))
    p.add_argument('--store',action='store_true')
    a=p.parse_args()
    run('nodescheck')
    run('counts')
    if a.work:
        one,five,ang,rh=(t.resolve()for t in a.work)
        run('columns',one,rh,ang)
        run('sizecost',one,five)
        run('highguards',ang,rh)
    from protect import run_guards,fees
    from math import ceil
    q=run_guards(dict(np.load(home/'guarded.npz')))
    file=home/'budget.json'
    baseline=json.loads(file.read_bytes())
    for name,k in q.items():
        np.testing.assert_allclose(k['matrix'],baseline[name]['matrix'],rtol=1.e-10,atol=1.e-12)
    # Add one part in 10^6 and round all nonzero entries up on a common decimal grid.
    vals=q['full']['matrix']
    rows=[[str((ceil(v*(1+1.e-6)*1.e8)+1)/1.e8)if v else '0' for v in row]for row in vals]
    fee=fees(np.array(rows,dtype=float))['total']
    result=dict(matrix=rows,units='micro',total_upper=str((ceil(fee*(1+1.e-6)*1.e6)+1)/1.e6))
    print('Conditional A1 upper',result)
    dest=home/'cert.json'
    if a.store:
        with dest.open('x')as fp:json.dump(result,fp,indent=1);fp.write('\n')
    if dest.exists():assert json.loads(dest.read_bytes())==result
if __name__=='__main__':main()
