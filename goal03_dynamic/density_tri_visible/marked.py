"""Independent marked-generator reconstruction of J dot v."""
from current import *
sys.path.insert(0,str(here.parent/'density_phase_audit'))
import expand as ex
def validate():
    assert list(z.X)==ex.V
    h=bytes([z.id0[axes[0]],z.id0[axes[1]],122-z.id0[axes[2]]])
    assert z.mom(h)==z.zero
    A=Counter()
    c=[ex.kernel(h[i],(122-h[(i+1)%3],122-h[(i+2)%3]))for i in range(3)]
    m=sum(Q[j]*v for j,v in zip(h,c))/sum(Q[j]for j in h)
    # 2 for the two ordered visible inputs and 2 for the conjugate triangle.
    a=[4*(t-m)for t in c]
    assert sum(Q[j]*w for j,w in zip(h,a))==0
    for i in range(3):
        for L,y in ex.column(h,5,[i]).items():A[L]+=a[i]*y
    A=Counter({H:x for H,x in A.items()if x})
    assert A==current()
    assert A[b'']==labels()['J2'][b'']
    note=dict(orientation=h.hex(),factors=list(map(str,a)),source=len(A),mean=str(A[b'']))
    if '--store'in sys.argv:
        with (here/'marked.json').open('x')as t:json.dump(note,t,indent=1);t.write('\n')
    else:assert note==read('density_tri_visible/marked')
    print(note)
if __name__=='__main__':validate()
