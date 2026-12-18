"""Deterministic replay of both lower endpoints and the joint posterior dual.
Optional --cold also recomputes the CPU quadrature blocks.
"""
from suite import *
if __name__=='__main__':
    for folder,names in [
        ('upper_a_review','guard verify'),('joint_review','cube wire optimal'),
        ('b_fiber','support independent'),('b_lower','checks quote'),
        ('b_review','verify'),('b_noise','checks mixed edge'),('b_noise_review','corrected angles'),('a_lower','independent audit price quote')]:
        for name in names.split():
            file=folder+'/'+name
            run(file+'.py',file+'.txt' if (base/(file+'.txt')).is_file() else None)
    run('first_bounds.py')
    run('second_bounds.py')
    if '--cold' in sys.argv:
        run('b_lower/formal.py',args=['replay'])
        run('upper_a_review/full.py')
