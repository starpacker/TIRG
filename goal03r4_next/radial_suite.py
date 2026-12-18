"""Stopped acceptance count and radial transport, original MH branches."""
from suite import *
if __name__=='__main__':
    for name in ('formula','checks','diagonal'):
        p='tangent_radial/'+name
        run(p+'.py',p+'.txt')
    if '--pilot' in sys.argv:
        for name in ('energy','weights','cubic','rotate'):
            p='tangent_radial/'+name
            run(p+'.py',p+'.txt')
