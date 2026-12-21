"""Classify old graph costs by sorted slot pattern, preserving exact integer masses."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_hist_blocks'))
from cap import *
from collections import defaultdict
def part(cam,tag,lim=8,verbose=True):
    pp=entries(cam,tag)
    U,V,W,X,Y,Z=graph_indices()
    classes=Counter();pair=Counter()
    for g,cnt in Counter(orientations().values()).items():
        T=np.array([permute(g,k)for k in range(8)])
        other=(T[Z],T[V],T[W])
        for n,t,h,x,y in G['graphs']():
            if n!=lim:continue
            a,b,i=h[0];d,e,s=h[1]
            j=x[0][2];m=x[1][2];k=y[0][2];l=y[1][2]
            z=pp(a,b,i,j,l,0)[U,V,X]*pp(d,e,s,j,k,0)[other]
            z=np.minimum(z,pp(a,d,j,i,s,g)[V,U,Z]*pp(b,e,m,i,s,g)[Y,U,Z])
            z=np.minimum(z,pp(a,e,k,i,s,g)[W,U,Z]*pp(b,d,l,i,s,g)[X,U,Z])
            total=sum(1+isqrt(q-1) for q in z.flat if q)
            labels=(tuple(sorted((i,s))),tuple(sorted((tuple(sorted((j,m))),tuple(sorted((k,l)))))))
            classes[labels]+=cnt*total
            pair[tuple(sorted((a,b,d,e)))]+=cnt*total
    pp.cache_clear()
    if verbose:
        print('total',sum(classes.values())/3e32)
        for cls,x in classes.most_common(10):print(cls,x/3e32)
        print('ranks',[(k,round(x/3e32,6))for k,x in pair.most_common(10)])
    return classes
if __name__=='__main__':part(*sys.argv[1:3],int(sys.argv[3]))
