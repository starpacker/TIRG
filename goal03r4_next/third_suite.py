"""Independent and upstream checks of the tail lift and restricted posterior support."""
from suite import *
if __name__=='__main__':
    for folder,names in [
        ('b_noise_review','replay'),('a_lower/cone','audit radial force'),
        ('a_lower/layer','t4 ordered transfer second quote_layer'),
        ('layer_review','directions angle spectral transport ledger'),
        ('a_dynamic','bounded quote'),('dynamic_review','rebates trigger prefix clipped')]:
        for name in names.split():
            file=folder+'/'+name
            run(file+'.py',file+'.txt' if (base/(file+'.txt')).is_file() else None)
    run('second_bounds.py')
    run('third_bounds.py')
    if '--cold' in sys.argv:
        run('layer_review/cold.py')
        run('dynamic_review/cold.py')
