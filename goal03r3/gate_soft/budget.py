"""Development-only cost diagnosis before the historical full-field scan."""
from certificate import *
from majorant import enclosure
from probe import S,X
def budget():
    constants()
    w,t=correction()
    spans=np.stack([enclosure(X,S,h/100) for h in radii])
    peak=spans.max(1)
    for inflation in (1.,1.5,2.):
        for i,c in enumerate(scales):
            # Old logs extrapolated in the linear regime, not a bound.
            old=R('6.4')*R('.628')*R('.24')*1000/c
            base=(w*(1-iv.exp((-old-R('12.5'))/N))+R('.99')*t)*c/1000
            tail=R('2.74')*R('4e-9')
            valid=True
            for l,v in zip(levels[i:],levels[i+1:]+(2740000,)):
                h=max((a for a,b in zip(radii,peak) if inflation*b+.00005<l/units),default=-1)
                if h<0:
                    valid=False
                    break
                tail+=R(v-l)/units*pi_tail(h)
            print('forecast, multiplier, scale, product, excess, total',inflation,c,
              float(base.b),float(tail.b) if valid else 'no forecast',
              float((R('.000185143')+16*(base+tail)).b) if valid else 'no forecast')
if __name__=='__main__':budget()
