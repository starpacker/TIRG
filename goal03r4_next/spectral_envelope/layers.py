"""Design data. Physical exceptional-energy bounds carry no unbounded operator assumption."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path[:0]=[str(root),str(root/'goal03r4_next/a_lower/layer')]
import ordered as o
def rows():
    return [[o.end(o.th.layer(i,k)) if k<90 else 0 for i in range(1,48)] for k in range(40,91)]
if __name__=='__main__':
    import numpy as np
    v=np.array(rows(),dtype=float)
    np.savetxt(here/'layers.tsv',np.column_stack([np.arange(40,91),v]),fmt='%.13g')
    print('total static excess by k',v.sum(1)[:15])
