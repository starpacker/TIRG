"""Single-field gate and independent integration checks. No trajectories."""
from suite import *
if __name__=='__main__':
    for folder,names in [('tangent_higher','audit'),('gate_source','check price'),
                         ('gate_review/source','plan guards dense receipt switch')]:
        for name in names.split():
            p=folder+'/'+name
            run(p+'.py',p+'.txt')
    if '--cold' in sys.argv:run('gate_source/launch.py',args=['cold','5'])
    elif '--first' in sys.argv:run('gate_source/launch.py',args=['first'])
    if '--pilot' in sys.argv:
        for name in ('probe','engine','cost','bounds'):
            run('gate_source/'+name+'.py','gate_source/'+name+'.txt')
