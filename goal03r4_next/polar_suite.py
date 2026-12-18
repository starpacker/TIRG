"""Moment pricing, synthetic coupled replacement, 78-digit independent checks."""
from suite import *
if __name__=='__main__':
    for folder,names in [('polarized','check moment tilt cost'),
                         ('polar_review','paired check'),('polar_audit','factors audit')]:
        for name in names.split():
            p=folder+'/'+name
            run(p+'.py',p+'.txt')
