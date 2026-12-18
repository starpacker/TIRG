"""Directional exponents visible at a single proposal, not the full gate charge."""
from suite import *
if __name__=='__main__':
    for folder,names in [('tangent','warrant_fix'),('forcing','cover price'),
          ('forcing_review','cover guards receipt'),('tangent_source','diagram q4 radial power')]:
        for name in names.split():
            p=folder+'/'+name
            run(p+'.py',p+'.txt')
    run('forcing/launch.py',args=['check'])
    if '--cold' in sys.argv:
        run('forcing/launch.py',args=['cold','4'])
    if '--pilot' in sys.argv:
        for name in ('price','high','current','curved','estimate','inputs'):
            run('tangent_source/'+name+'.py','tangent_source/'+name+'.txt')
