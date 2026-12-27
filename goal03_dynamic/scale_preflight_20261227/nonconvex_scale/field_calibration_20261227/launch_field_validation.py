from field_strang_validation import *
from field_pooled_selection import pooled
from multiprocessing import Pool
def task(R):
    if not (here/f'R{R}_round2.json').exists():return
    p=pooled(R);paired(R,float(p[0]),float(p[1]),202612270730+R,n=12,h=.004,burn=6.,sample=12.,tag='validate1')
if __name__=='__main__':
    import sys
    rr=list(map(int,sys.argv[1:]))or[3,4,5]
    with Pool(len(rr))as p:p.map(task,rr)
