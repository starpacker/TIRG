"""Read-only replay of signed orbit contractions, weighted currents and the one-box bounds."""
from pathlib import Path
from hashlib import sha256
import sys,json,os,subprocess
here=Path(__file__).resolve().parent
root=here.parents[1]
def run(src,out):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    data=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here.parent/(src+'.py'))],cwd=root,env=env)
    a=json.loads(data)
    assert a==json.loads((here.parent/(out+'.json')).read_bytes()),src
    print('Verified',out,flush=True)
    return a
if __name__=='__main__':
    assert __debug__
    for s in (here/'SHA256SUMS').read_text('utf8').splitlines():
        h,path=s.split('  ',1)
        assert sha256((root/path).read_bytes()).hexdigest()==h,path
    if '--full' in sys.argv:
        run('current_cv/control','current_cv/full')
        run('current_cv/weighted_control','current_cv/weighted')
        run('current_cv/shift','current_cv/shift')
        run('force_cv/costs','force_cv/costs')
        run('force_cv/joint','force_cv/checked')
        run('channel/rates','channel/rates')
        run('channel_review/ranks','channel_review/ranks')
    run('current_review/check_cv','current_review/checked')
    run('channel_review/stair','channel_review/stair')
    run('channel_review/group','channel_review/group')
    for f in ['orbit','rescale','edge','account']:
        a=run('channel/'+f,'channel/'+f)
    print('A one channel',a['centered_ten_leg_only']['cost'],flush=True)
    print('Stationary nats',{k:v['I_0_ss'] for k,v in a['camera_KL_nats'].items()})
    assert a['A_witness']['sign'] is None and not a['reopen'] and not a['gate_D']
    print('OPEN. Three-law transfer and Gate D unresolved.')
