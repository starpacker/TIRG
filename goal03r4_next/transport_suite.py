"""Conditional dynamics transfer, comparisons, and only the verified launch costs."""
from suite import *
if __name__=='__main__':
    for folder,names in [('memory_response','inputs verify contrast split checks'),
            ('tangent','static_score warrant_fix price room'),
            ('tangent_review','finite gaussian harmonic static'),
            ('atom_lift','origin check points'),
            ('velocity','verify control'),
            ('affine_review','coeff envelope rounding receipt'),
            ('polar_audit','gauge_triplets gauge_shells gauge_gate gauge_match gauge_codes gauge_probe')]:
        for name in names.split():
            p=folder+'/'+name
            run(p+'.py',p+'.txt')
    run('tangent/launch.py',args=['check'])
    if '--cold' in sys.argv:
        run('tangent/launch.py',args=['cold','4'])
    if '--pilot' in sys.argv:
        for name in ('prep','fiber','gram'):
            run('tangent/'+name+'.py','tangent/'+name+'.txt')
