"""Rebuild the conditional price from positive and signed error ledgers."""
import sys,os,tempfile,subprocess
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
from transfer_guard import *
def run_file(path):
    subprocess.run([sys.executable,'-B','-X','utf8',str(path)],check=True)
def summary():
    h=read(base3/'margin.json')['best']
    l=read(base3/'low.json')['total']
    r=read(base3/'transfer.json')['total']
    t=read(base3.parent/'density_interp_three'/'checked.json')['all']
    pad=F('1.0001')
    data=[]
    for i in range(3):
        row=[]
        for j in range(3):
            a=F(h['matrix'][i][j])+F(l['matrix'][i][j])
            u=F(r['matrix'][i][j])+F(t['matrix'][i][j])
            row.append(F(bd.fixed(a*pad+u,14)))
        data.append(row)
    price=bd.charges(data)
    return dict(pad=str(pad),protected=price)
if __name__=='__main__':
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-bern-fp-')as wd:
            os.environ['TIRG_PRE_D3']=wd
            for file in (local/'single.py',local/'budget.py',stage/'pull.py',base3/'norms3.py'):run_file(file)
    if '--algebra'in sys.argv or '--full'in sys.argv:
        for file in ['margin','low']:run_file(base3/(file+'.py'))
    condition()
    exact_nodes()
    assert run()==read(base3/'transfer.json')
    import spectra
    assert spectra.generate()==read(base3/'spectra.json')
    result=summary()
    print(result)
    file=base3/'checked.json'
    if '--store'in sys.argv:
        with file.open('x')as fp:json.dump(result,fp,indent=1);fp.write('\n')
    else:assert read(file)==result
